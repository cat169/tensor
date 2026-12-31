function out = run_music_comparison()
% 在项目根目录复用 125 份无硬剪枝末轮快照，按物理编号输出误差及竞争峰。
% 真值仅用于重放核验和离线评分。返回新建结果目录。
addpath('src')
old = rng;
restore = onCleanup(@() rng(old));
base = fullfile('results', 'ard_20270101_005205_550');
load(fullfile(base, 'settings.mat'), 'T', 'scenarios')
source = load(fullfile(base, 'settings.mat'), 'base');
assert(height(T) == 125)
cfg = config();
fit = rmfield(cfg, {'path_status','ue_position','snr_db'});
out = fullfile('results', ['music_' datestr(now, 'yyyymmdd_HHMMSS_FFF')]);
assert(~isfolder(out))
mkdir(out)
save(fullfile(out, 'settings.mat'), 'cfg', 'T', 'scenarios', 'base')
q = 2 * pi * cfg.spacing / cfg.wavelength;
rows = cell(height(T) * cfg.L, 1);
peaks = cell(height(T) * cfg.L, 1);
seconds = zeros(height(T), 1);
for j = 1:height(T)
    file = sprintf('trial_%03d.mat', j);
    x = load(fullfile(base, file), 'S', 'Y', 'Omega', 'file');
    cfg.path_status = [0 scenarios(T.scenario(j), :)];
    cfg.snr_db = T.snr_db(j);
    rng(T.seed(j), 'twister')
    [Y, Omega, truth] = generate_signal(cfg);
    assert(isequal(Y, x.Y) && isequal(Omega, x.Omega))
    original = load(fullfile(source.base, x.file), 'truth');
    assert(isequal(truth, original.truth))
    [A, B, C, D] = x.S{end, :};
    [active, ids] = detect_paths(A, B, C, D, cfg.energy_threshold);
    timer = tic;
    [p, info] = estimate_parameters(A, C, D, Omega, ids, fit);
    seconds(j) = toc(timer);
    save(fullfile(out, file), 'p', 'info', 'ids')
    for l = 1:cfg.L
        k = (j - 1) * cfg.L + l;
        key = T(j, {'scenario','snr_db','trial','seed'});
        key.ris = l;
        key.actual = ismember(l, truth.path_ids);
        key.detected = active(l);
        key.valid = p.valid(l);
        key.phi_u = p.phi_u(l);
        key.tau_s = p.tau(l);
        key.phi_x = p.phi_x(l);
        key.phi_z = p.phi_z(l);
        key.ue_error = NaN;
        key.delay_ns = NaN;
        key.range_m = NaN;
        key.x_wrapped = NaN;
        key.z_wrapped = NaN;
        key.uv_error = NaN;
        key.single_error = NaN;
        key.coarse_error = NaN;
        key.winner = NaN;
        key.nearest_peak_error = NaN;
        key.peak_mismatch = NaN;
        if active(l)
            r = info.ris{l};
            key.winner = r.winner;
            P = repmat(key(:, 1:5), cfg.music_peaks, 1);
            P.peak = (1:cfg.music_peaks).';
            P.coarse_x = r.coarse(1, :).';
            P.coarse_z = r.coarse(2, :).';
            P.coarse_score = r.coarse_score.';
            P.refined_x = r.refined(1, :).';
            P.refined_z = r.refined(2, :).';
            P.score = r.score.';
            P.exitflag = r.exitflag.';
            P.selected = P.peak == r.winner;
            peaks{k} = P;
        end
        if key.actual && key.valid
            key.ue_error = angle(exp(1i * (p.phi_u(l) - truth.phi_u(l + 1))));
            key.delay_ns = (p.tau(l) - truth.tau(l + 1)) * 1e9;
            key.range_m = cfg.c * key.delay_ns * 1e-9;
            ref = [truth.phi_x(l); truth.phi_z(l)];
            wrapped = angle(exp(1i * ([p.phi_x(l); p.phi_z(l)] - ref)));
            key.x_wrapped = wrapped(1);
            key.z_wrapped = wrapped(2);
            uv = (ref - r.mu) / q;
            key.uv_error = norm(r.uv - uv);
            % 峰选定后才用真值离线检查：是否另有更接近真方向的独立峰。
            distances = vecnorm(r.refined - uv, 2, 1);
            [key.nearest_peak_error, nearest] = min(distances, [], 'omitnan');
            separated = norm(r.refined(:, nearest) - r.uv) > 2 * fit.music_disk_step;
            key.peak_mismatch = double(separated && key.uv_error > key.nearest_peak_error);
            key.single_error = norm(r.refined(:, 1) - uv);
            key.coarse_error = norm(r.coarse(:, 1) - uv);
        end
        rows{k} = key;
    end
end

%% 逐条记录与条件 RMSE，漏检、虚警和提取失败单独计数
R = vertcat(rows{:});
writetable(R, fullfile(out, 'paths.csv'))
used = ~cellfun(@isempty, peaks);
if any(used)
    writetable(vertcat(peaks{used}), fullfile(out, 'peaks.csv'))
end
timing = T(:, {'scenario','snr_db','trial','seed'});
timing.seconds = seconds;
writetable(timing, fullfile(out, 'timing.csv'))
[G, U] = findgroups(R(:, {'scenario','snr_db'}));
U.scored = splitapply(@sum, R.actual & R.valid, G);
U.missed = splitapply(@sum, R.actual & ~R.detected, G);
U.false_alarm = splitapply(@sum, ~R.actual & R.detected, G);
U.failed = splitapply(@sum, R.detected & ~R.valid, G);
metrics = {'ue_error','delay_ns','range_m','x_wrapped','z_wrapped','uv_error','single_error','coarse_error'};
for j = 1:numel(metrics)
    name = metrics{j};
    U.(['rmse_' name]) = splitapply(@(v) sqrt(mean(v.^2, 'omitnan')), R.(name), G);
end
% 仅用于标记明显方向偏差，不能据此断言发生了错误选峰。
U.large_uv = splitapply(@sum, R.uv_error > 0.1, G);
U.large_single = splitapply(@sum, R.single_error > 0.1, G);
U.peak_changed = splitapply(@sum, R.actual & R.valid & R.winner > 1, G);
U.peak_mismatch_rate = splitapply(@(v) mean(v, 'omitnan'), R.peak_mismatch, G);
U.large_uv_rate = U.large_uv ./ U.scored;
U.large_single_rate = U.large_single ./ U.scored;
writetable(U, fullfile(out, 'summary.csv'))
end
