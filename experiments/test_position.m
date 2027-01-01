function out = test_position()
% 重放历史 MUSIC 批次，返回本次独立结果目录。需 Optimization Toolbox。
root = fileparts(fileparts(mfilename('fullpath')));
old_path = path;
old_rng = rng;
restore_path = onCleanup(@() path(old_path));
restore_rng = onCleanup(@() rng(old_rng));
addpath(root, fullfile(root, 'src'));
cfg = config();
fit = rmfield(cfg, {'ue_position', 'path_status', 'snr_db'});
source = fullfile(root, 'results', 'music_20270101_015449_383', 'paths.csv');
paths = readtable(source);
[group, keys] = findgroups(paths(:, {'scenario','snr_db','trial','seed'}));
out = fullfile(root, 'results', ['position_' char(datetime('now','Format','yyyyMMdd_HHmmss_SSS'))]);
assert(~isfolder(out))
mkdir(out);
rows = cell(height(keys), 1);

%% 逐样本重放，仅前端使用 CSV 中的检出编号与估计参数
for i = 1:height(keys)
    t = sortrows(paths(group == i, :), 'ris');
    assert(isequal(t.ris, (1:cfg.L).'))
    cfg.path_status = [0 t.actual.'];
    cfg.snr_db = keys.snr_db(i);
    rng(keys.seed(i), 'twister');
    [Y, Omega, truth] = generate_signal(cfg);
    params.active_ids = find(t.detected).';
    params.tau = t.tau_s.';
    params.phi_u = t.phi_u.';
    params.phi_x = t.phi_x.';
    params.phi_z = t.phi_z.';

    %% 理论下界单独计算，真值中的首列为直达路径
    exact.active_ids = truth.path_ids;
    exact.tau = truth.tau(2:end);
    exact.phi_u = truth.phi_u(2:end);
    exact.phi_x = truth.phi_x;
    exact.phi_z = truth.phi_z;
    rho = truth.rho(exact.active_ids + 1);
    [J0, ~, S] = channel_fim(exact, Omega, fit, truth.noise_variance, [], rho);
    assert(norm(S * rho(:) - truth.channel(:)) < 1e-10 * norm(truth.channel(:)))
    check = logical(t.actual & t.valid);
    delay = (t.tau_s - exact.tau.') * 1e9;
    assert(all(abs(delay(check) - t.delay_ns(check)) < 1e-8))
    peb = position_peb(J0, exact.active_ids, cfg.ue_position, fit);
    if i == 1
        initial = position_geometry(exact, fit);
        assert(norm(initial - cfg.ue_position) < 1e-8)
        [J_clean, gain] = channel_fim(exact, Omega, fit, truth.noise_variance, truth.channel);
        assert(norm(gain - rho(:)) < 1e-9 * norm(rho))
        assert(norm(J_clean - J0, 'fro') < 1e-9 * norm(J0, 'fro'))
        assert(norm(position_nls(exact, fit, initial) - initial) < 1e-7)
        assert(norm(position_wnls(exact, fit, initial, J0) - initial) < 1e-7)
    end

    %% 共同初值耗时单列，两个优化方法均计入初值
    positions = nan(3, 3);
    elapsed = nan(1, 3);
    flags = nan(1, 2);
    if ~isempty(params.active_ids) && all(t.valid(params.active_ids))
        timer = tic;
        initial = position_geometry(params, fit);
        elapsed(1) = toc(timer);
        positions(:, 1) = initial;
        timer = tic;
        [positions(:, 2), flags(1)] = position_nls(params, fit, initial);
        elapsed(2) = elapsed(1) + toc(timer);
        timer = tic;
        J = channel_fim(params, Omega, fit, 1, Y);
        [positions(:, 3), flags(2)] = position_wnls(params, fit, initial, J);
        elapsed(3) = elapsed(1) + toc(timer);
    end
    r = keys(i, :);
    r.missed = sum(t.actual & ~t.detected);
    r.false_alarm = sum(~t.actual & t.detected);
    r.exitflag = flags;
    r.peb = peb;
    r.error = vecnorm(positions - cfg.ue_position);
    r.xyz_error = reshape(positions - cfg.ue_position, 1, []);
    r.ms = 1000 * elapsed;
    rows{i} = r;
end
samples = vertcat(rows{:});
writetable(samples, fullfile(out, 'samples.csv'));
save(fullfile(out, 'samples.mat'), 'samples', 'source', 'fit');

%% 按场景及 SNR 统计，场景 0 汇总全部观测
summary = table();
fig = figure('Visible', 'off');
tiledlayout(2, 3);
for scene = [0 unique(samples.scenario).']
    curves = [];
    for snr = unique(samples.snr_db).'
        batch = samples(samples.snr_db == snr & (scene == 0 | samples.scenario == scene), :);
        line = table(scene, snr);
        line.count = height(batch);
        line.invalid = sum(~isfinite(batch.error), 1);
        line.nonconverged = sum(batch.exitflag <= 0, 1);
        line.rmse = sqrt(mean(batch.error.^2, 1));
        line.peb = sqrt(mean(batch.peb.^2));
        line.axis_rmse = sqrt(mean(batch.xyz_error.^2, 1));
        line.median = median(batch.error, 1);
        line.p90 = prctile(batch.error, 90, 1);
        line.p95 = prctile(batch.error, 95, 1);
        line.worst = max(batch.error, [], 1, 'includenan');
        line.ms = mean(batch.ms, 1);
        summary = [summary; line];
        curves = [curves; snr line.rmse line.peb];
    end
    nexttile
    semilogy(curves(:, 1), curves(:, 2:end), '-o')
    grid on
    title(sprintf('Scene %d', scene))
    xlabel('SNR (dB)')
    ylabel('RMSE / PEB (m)')
    legend('Geometry', 'NLS', 'FIM-WNLS', 'PEB', 'Location', 'best')
end
writetable(summary, fullfile(out, 'summary.csv'));
exportgraphics(fig, fullfile(out, 'comparison.png'), 'Resolution', 300)
close(fig)
end
