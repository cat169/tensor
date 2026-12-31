function [results_dir, snapshots, core_seconds, initial_rng] = main(num_trials, cfg)
% main() 使用 config.m 的试验次数，main(1) 只运行一组。
% 每次运行独立建目录，逐样本保存输入、真值和归一化尺度的最终因子。

%% 准备本次实验
root = fileparts(mfilename('fullpath'));
original_path = path;
restore_path = onCleanup(@() path(original_path));
addpath(fullfile(root, 'src'));

% 实验可传入独立配置，默认入口仍使用 config.m。
if nargin < 2
    cfg = config();
end
if nargin >= 1
    cfg.num_trials = num_trials;
end

run_id = char(datetime('now', 'Format', 'yyyyMMdd_HHmmss_SSS'));
results_dir = fullfile(root, 'results', run_id);
assert(~isfolder(results_dir))
mkdir(results_dir);
save(fullfile(results_dir, 'config.mat'), 'cfg');

%% 正式入口仅处理无 LoS 的 RIS 观测
assert(cfg.path_status(1) == 0)
fit = rmfield(cfg, {'ue_position','path_status','snr_db'});
for trial = 1:cfg.num_trials
    seed = cfg.random_seed + trial - 1;
    rng(seed, 'twister');

    [Y, Omega, truth] = generate_signal(cfg);
    if nargout > 1
        initial_rng = rng;
        timer = tic;
        [M_A, B, M_C, M_D, history, snapshots] = vbcp_proposed(Y, fit);
        core_seconds = toc(timer);
    else
        [M_A, B, M_C, M_D, history] = vbcp_proposed(Y, fit);
    end

    ris_detected = history.active;
    active_ids = history.active_ids;
    estimated_rank = history.estimated_rank;

    % 参数提取独立计时，保持 core_seconds 的分解计时口径。
    music_timer = tic;
    [params, music_info] = estimate_parameters(M_A, M_C, M_D, Omega, active_ids, fit);
    music_seconds = toc(music_timer);

    % 末轮仅用检出路径恢复物理信道。无检出时重构为零。
    channel_estimate = zeros(cfg.NU, cfg.NB * cfg.G * cfg.K);
    if ~isempty(active_ids)
        Z = khatri_rao(M_D(:, active_ids), M_C(:, active_ids), B(:, active_ids));
        channel_estimate = history.scale * (M_A(:, active_ids) * Z.');
    end
    residual = truth.channel(:) - channel_estimate(:);
    nmse = norm(residual)^2 / norm(truth.channel(:))^2;

    filename = sprintf('trial_%03d.mat', trial);
    save(fullfile(results_dir, filename), 'seed', 'Y', 'Omega', 'truth', ...
        'M_A', 'B', 'M_C', 'M_D', 'history', 'ris_detected', 'active_ids', 'estimated_rank', 'nmse', ...
        'params', 'music_info', 'music_seconds');

    fprintf('试验 %d/%d，最终秩 %d，NMSE %.3f dB\n', ...
        trial, cfg.num_trials, estimated_rank, 10 * log10(nmse));
end
end
