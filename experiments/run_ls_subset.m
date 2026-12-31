function run_ls_subset(folder, subset)
% 给定不重复的场景和试验号，直接读取原观测；评分在计时外。
root = fileparts(fileparts(mfilename('fullpath')));
old = path;
restore = onCleanup(@() path(old));
addpath(fullfile(root, 'src'));
load(fullfile(folder, 'inputs.mat'), 'source');
for j = 1:size(subset, 1)
    name = sprintf('scene%d_trial%02d.mat', subset(j, 1), subset(j, 2));
    load(fullfile(source, name), 'Y', 'cfg', 'truth');
    t = tic;
    [~, ~, ~, ~, history, snapshots, info] = vbcp_known_B(Y, cfg, @init_known_B_ls);
    seconds = toc(t);
    save(fullfile(folder, name), 'name', 'history', 'snapshots', 'info', 'seconds');
    v = known_score(snapshots(end, :), history.scale, history.column_ids, info.factors{2}, truth, true);
    fprintf('%s R=%d NMSE=%.5f dB\n', name, history.rank(end), 10 * log10(v))
end
end
