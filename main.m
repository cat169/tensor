function out = main(cfg, sim)
% 每个场景和 SNR 对应一个 MAT，返回本次实验的独立目录。
root = fileparts(mfilename('fullpath'));
old_path = path;
old_rng = rng;
restore_path = onCleanup(@() path(old_path));
restore_rng = onCleanup(@() rng(old_rng));
addpath(fullfile(root, 'src'));
out = fullfile(root, 'results', char(datetime('now', 'Format', 'yyyyMMdd_HHmmss_SSS')));
assert(~isfolder(out))
mkdir(out);

%% 记录源码，便于按种子重放而无需保存观测张量
source = fullfile(out, 'source');
mkdir(source);
copyfile(fullfile(root, 'src'), fullfile(source, 'src'));
copyfile(fullfile(root, 'config.m'), source);
copyfile(fullfile(root, 'main.m'), source);
version_id = version;
rows = cell(size(sim.path_status, 1), numel(sim.snr_db));
for scene = 1:size(sim.path_status, 1)
    condition = sim;
    condition.path_status = sim.path_status(scene, :);
    for k = 1:numel(sim.snr_db)
        condition.snr_db = sim.snr_db(k);
        results = cell(sim.num_trials, 1);
        batch_timer = tic;
        parfor trial = 1:sim.num_trials
            % 跨条件配对，同一条件内每次试验独立生成随机 RIS 相位。
            seed = sim.random_seed + trial - 1;
            results{trial} = run_trial(cfg, condition, seed);
        end
        elapsed_s = toc(batch_timer);
        trials = vertcat(results{:});
        summary = evaluate_performance(trials, scene, condition);
        summary.elapsed_s = elapsed_s;
        rows{scene, k} = summary;
        name = sprintf('scene_%02d_snr_%+03ddB.mat', scene, condition.snr_db);
        save(fullfile(out, name), 'cfg', 'condition', 'version_id', 'trials', 'summary');
        disp(summary)
    end
end
summary = vertcat(rows{:});
writetable(summary, fullfile(out, 'summary.csv'));
plot_results(out);
end

function record = run_trial(cfg, condition, seed)
% 单次观测只在工作进程中保留，回传参数、误差和计时。
rng(seed, 'twister');
timer = tic;
[Y, Omega, truth] = generate_signal(cfg, condition);
record.generate_ms = 1000 * toc(timer);

%% 从观测估计路径及参数，实际定位不访问真值
timer = tic;
[A, C, D, active, H_est, noise_var] = vbcp(Y, cfg);
record.vbcp_ms = 1000 * toc(timer);
timer = tic;
est = estimate_parameters(Y, A, C, D, active, Omega, noise_var, cfg);
record.music_ls_ms = 1000 * toc(timer);
record.position = nan(3, 1);
record.exitflag = NaN;
record.wnls_ms = NaN;
if any(active) && all(est.valid(active))
    timer = tic;
    [record.position, record.exitflag] = position_wnls(est, Omega, cfg);
    record.wnls_ms = 1000 * toc(timer);
end

%% 理论界和离线误差
timer = tic;
J = channel_fim(truth, Omega, cfg);
ids = truth.active_ids;
[record.peb_m, record.position_crb] = position_peb(J, ids, condition.ue_position, cfg);
record.channel_crb = nan(4, cfg.L);
if rank(J) == size(J, 1)
    covariance = J \ eye(size(J));
    record.channel_crb(:, ids) = reshape(diag(covariance), 4, []);
    record.channel_crb(1, ids) = record.channel_crb(1, ids) / cfg.c^2;
end
record.bounds_ms = 1000 * toc(timer);
record.seed = seed;
record.nmse = norm(H_est(:) - truth.channel(:))^2 / norm(truth.channel(:))^2;
record.truth = rmfield(truth, 'channel');
record.est = est;
record.true_position = condition.ue_position;
record.error_m = norm(record.position - condition.ue_position);
record.missed = nnz(truth.active & ~active);
record.false_alarm = nnz(~truth.active & active);
record.correct = isequal(active, truth.active);

%% 行顺序为时延(s)、UE、RIS x、RIS z(rad)
phase_error = [est.phi_u - truth.phi_u; est.phi_x - truth.phi_x; est.phi_z - truth.phi_z];
record.channel_error = [est.tau - truth.tau; angle(exp(1i * phase_error))];
scale = 2 * pi * cfg.spacing / cfg.wavelength;
record.direction_error = phase_error(2:3, :) / scale;
record.matched = truth.active & active & est.valid;
record.invalid_paths = nnz(active & ~est.valid);
end
