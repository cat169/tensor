function folder = run_ls_trials()
% 四个固定观测各十次独立随机初始化，再仅处理四个指定的 LS 样本。
root = fileparts(fileparts(mfilename('fullpath')));
old = path;
restore = onCleanup(@() path(old));
addpath(fullfile(root, 'src'));
source = fullfile(root, 'results', '20261231_172003_234');
folder = fullfile(root, 'results', char(datetime('now', 'Format', 'yyyyMMdd_HHmmss_SSS')));
mkdir(folder);
disp(folder)
first = [1 1; 1 2; 3 1; 3 2];
[scene, trial] = ndgrid(1:3, 1:10);
remaining = setdiff([scene(:) trial(:)], first, 'rows', 'stable');
save(fullfile(folder, 'inputs.mat'), 'source', 'first', 'remaining');
previous = rng;
reset = onCleanup(@() rng(previous));
for j = 1:4
    name = sprintf('scene%d_trial%02d.mat', first(j, 1), first(j, 2));
    load(fullfile(source, name), 'cfg', 'Y');
    for rep = 1:10
        seed = 410000 + 10 * (j - 1) + rep;
        rng(seed, 'twister');
        t = tic;
        [~, ~, ~, ~, history, snapshots] = vbcp_known_B(Y, cfg);
        seconds = toc(t);
        file = sprintf('random_%02d_%02d.mat', j, rep);
        save(fullfile(folder, file), 'name', 'seed', 'history', 'snapshots', 'seconds');
    end
end
run_ls_subset(folder, first);
end
