function out = run_no_pruning()
% 复用历史 C 组观测，仅关闭硬剪枝，输出配对批次目录。
addpath('src')
previous = rng;
restore = onCleanup(@() rng(previous));
base = 'results/detection_20270101_002131_405';
load(fullfile(base, 'settings.mat'), 'cfg', 'scenarios')
T = readtable(fullfile(base, 'samples.csv'), 'TextType', 'string');
T = T(T.group == "C", :);
assert(height(T) == 125 && cfg.prune_enable && cfg.max_iter == 100)
fit = rmfield(cfg, {'path_status','ue_position','snr_db'});
fit.prune_enable = false;
out = fullfile('results', ['ard_' datestr(now, 'yyyymmdd_HHMMSS_FFF')]);
assert(~isfolder(out))
mkdir(out)
save(fullfile(out, 'settings.mat'), 'fit', 'base', 'T', 'scenarios')
V = T(:, 1:4);
checks = zeros(height(T), 9);
for j = 1:height(T)
    file = sprintf('S%d_%d_%d_C.mat', T.scenario(j), T.snr_db(j), T.trial(j));
    old = load(fullfile(base, file));
    assert(isequal(old.key, T(j, 1:5)) && abs(old.seconds - T.seconds(j)) < 1e-12)
    cfg.path_status = [0 scenarios(T.scenario(j), :)];
    cfg.snr_db = T.snr_db(j);
    rng(T.seed(j), 'twister')
    [replay, Omega, ref] = generate_signal(cfg);
    assert(isequal(replay, old.Y) && isequal(ref, old.truth))
    Y = old.Y;
    rng(T.seed(j) + 10000, 'twister')
    timer = tic;
    [~, ~, ~, ~, h, S, info] = vbcp_known_B(Y, fit, @init_known_B_ls);
    seconds = toc(timer);
    save(fullfile(out, sprintf('trial_%03d.mat', j)), 'Y', 'Omega', 'S', 'h', 'info', 'seconds', 'file')
    checks(j, :) = verify_no_pruning(old, S, h, info, replay);
end
names = {'prefix','Y_error','scale_error','ls_error','init_error','factor_error','lambda_error','noise_error','rank_error'};
writetable([V array2table(checks, 'VariableNames', names)], fullfile(out, 'verification.csv'))
end
