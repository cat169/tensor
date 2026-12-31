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
mkdir(results_dir);
save(fullfile(results_dir, 'config.mat'), 'cfg');

%% 逐次生成观测并分解
for trial = 1:cfg.num_trials
    seed = cfg.random_seed + trial - 1;
    rng(seed, 'twister');

    [Y, Omega, truth] = generate_signal(cfg);
    if nargout > 1
        initial_rng = rng;
        timer = tic;
        [M_A, B, M_C, M_D, history, snapshots] = vbcp_known_B(Y, cfg);
        core_seconds = toc(timer);
    else
        [M_A, B, M_C, M_D, history] = vbcp_known_B(Y, cfg);
    end

    ris_detected = false(1, cfg.L);
    ris_detected(history.column_ids) = true;

    % 原尺度信道的第一模式展开。真值只在此处用于离线评价。
    channel_estimate = history.scale * (M_A * khatri_rao(M_D, M_C, B).');
    residual = truth.channel(:) - channel_estimate(:);
    nmse = norm(residual)^2 / norm(truth.channel(:))^2;

    filename = sprintf('trial_%03d.mat', trial);
    save(fullfile(results_dir, filename), 'seed', 'Y', 'Omega', 'truth', ...
        'M_A', 'B', 'M_C', 'M_D', 'history', 'ris_detected', 'nmse');

    fprintf('试验 %d/%d，最终秩 %d，NMSE %.3f dB\n', ...
        trial, cfg.num_trials, history.rank(end), 10 * log10(nmse));
end
end
