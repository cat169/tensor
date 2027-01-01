function out = run_joint()
% 从正式快照逐条件重放，三例串行验证通过后启动六进程批处理。
base = fullfile(pwd, 'results', '20270102_010603_188');
addpath(fullfile(base, 'source', 'src'))
out = fullfile('results', 'joint_' + string(datetime('now', 'Format', 'yyyyMMdd_HHmmss_SSS')));
mkdir(out)
disp(out)
load(fullfile(base, 'scene_02_snr_+20dB.mat'), 'cfg', 'condition', 'trials')
for i = [184 273 287]
    [~, f] = joint_trial(trials(i), cfg, condition, 2, i);
    fprintf('verified %d %.10f\n', i, f(1, 22))
end
parpool('local', 6);
files = dir(fullfile(base, 'scene_*.mat'));
for k = 1:numel(files)
    timer = tic;
    load(fullfile(base, files(k).name), 'cfg', 'condition', 'trials')
    scene = sscanf(files(k).name, 'scene_%d');
    n = condition.num_trials;
    paths = cell(n, 1);
    fits = cell(n, 1);
    blocks = cell(n, 1);
    pair = cell(n, 1);
    parfor i = 1:n
        [paths{i}, fits{i}, blocks{i}, pair{i}] = joint_trial(trials(i), cfg, condition, scene, i);
    end
    paths = vertcat(paths{:});
    fits = vertcat(fits{:});
    seconds = toc(timer);
    save(fullfile(out, files(k).name), 'paths', 'fits', 'blocks', 'pair', 'seconds', 'cfg', 'condition')
    fprintf('%s %.2f s\n', files(k).name, seconds)
end
end
