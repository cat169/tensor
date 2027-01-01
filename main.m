function out = main(cfg, sim)
% 输入 config 返回的系统和仿真配置，输出独立批次目录。
root = fileparts(mfilename('fullpath'));
old_path = path;
old_rng = rng;
restore_path = onCleanup(@() path(old_path));
restore_rng = onCleanup(@() rng(old_rng));
addpath(fullfile(root, 'src'));
out = fullfile(root, 'results', char(datetime('now', 'Format', 'yyyyMMdd_HHmmss_SSS')));
assert(~isfolder(out))
mkdir(out);
save(fullfile(out, 'config.mat'), 'cfg', 'sim');

%% 场景间复用相同种子，便于配对比较
rows = cell(size(sim.path_status, 1), numel(sim.snr_db));
for scene = 1:size(sim.path_status, 1)
    run = sim;
    run.path_status = sim.path_status(scene, :);
    for k = 1:numel(sim.snr_db)
        run.snr_db = sim.snr_db(k);
        trials = cell(sim.num_trials, 1);
        for trial = 1:sim.num_trials
            seed = sim.random_seed + trial - 1;
            rng(seed, 'twister');

            %% 信号生成、固定 B 分解及参数提取
            [Y, Omega, truth] = generate_signal(cfg, run);
            [M_A, M_C, M_D, active, H_est, noise_var] = vbcp(Y, cfg);
            est = estimate_parameters(Y, M_A, M_C, M_D, active, Omega, noise_var, cfg);

            %% 仅使用估计值定位，无有效解的试验仍保留
            positions = nan(3, 3);
            flags = nan(1, 2);
            if any(active) && all(est.valid(active))
                initial = position_geometry(est, cfg);
                positions(:, 1) = initial;
                [positions(:, 2), flags(1)] = position_nls(est, initial, cfg);
                J_est = channel_fim(est, Omega, cfg);
                [positions(:, 3), flags(2)] = position_wnls(est, initial, J_est, cfg);
            end

            %% 真值仅用于下界与离线评价
            J_true = channel_fim(truth, Omega, cfg);
            [peb, C_position] = position_peb(J_true, truth.active_ids, run.ue_position, cfg);
            C_channel = J_true \ eye(size(J_true));
            crb = reshape(diag(C_channel), 4, []);
            crb(1, :) = crb(1, :) / cfg.c^2;
            snr_db = run.snr_db;
            r = table(scene, snr_db, trial, seed, peb);
            r.nmse = norm(H_est(:) - truth.channel(:))^2 / norm(truth.channel(:))^2;
            r.missed = nnz(truth.active & ~active);
            r.false_alarm = nnz(active & ~truth.active);
            r.error_m = vecnorm(positions - run.ue_position);
            r.exitflag = flags;
            trials{trial} = r;
            name = sprintf('scene_%02d_snr_%02d_trial_%04d.mat', scene, k, trial);
            save(fullfile(out, name), 'r', 'truth', 'est', 'Omega', 'Y', ...
                'M_A', 'M_C', 'M_D', 'positions', 'crb', 'C_position');
        end
        rows{scene, k} = vertcat(trials{:});
    end
end

%% 三列顺序为几何、普通 NLS、FIM 加权 NLS
samples = vertcat(rows{:});
writetable(samples, fullfile(out, 'samples.csv'));
[group, summary] = findgroups(samples(:, {'scene','snr_db'}));
summary.rmse_m = splitapply(@(x) sqrt(mean(x.^2, 1)), samples.error_m, group);
summary.peb_m = splitapply(@(x) sqrt(mean(x.^2)), samples.peb, group);
summary.nmse_db = splitapply(@(x) 10 * log10(mean(x)), samples.nmse, group);
summary.missed = splitapply(@sum, samples.missed, group);
summary.false_alarm = splitapply(@sum, samples.false_alarm, group);
summary.invalid = splitapply(@(x) sum(~isfinite(x), 1), samples.error_m, group);
writetable(summary, fullfile(out, 'summary.csv'));
disp(summary)

fig = figure('Visible', 'off');
tiledlayout('flow');
for scene = 1:size(sim.path_status, 1)
    batch = summary(summary.scene == scene, :);
    nexttile
    semilogy(batch.snr_db, [batch.rmse_m batch.peb_m], '-o')
    grid on
    xlabel('SNR (dB)')
    ylabel('RMSE / PEB (m)')
    title(sprintf('Scene %d', scene))
    legend('Geometry', 'NLS', 'FIM-WNLS', 'PEB', 'Location', 'best')
end
exportgraphics(fig, fullfile(out, 'comparison.png'), 'Resolution', 300)
close(fig)
end
