function folder = run_known_pair()
% 三场景各十对。单次入口的输出直接作为第一对中的固定 B 结果。
root = fileparts(fileparts(mfilename('fullpath')));
old = path;
restore = onCleanup(@() path(old));
addpath(root, fullfile(root, 'src'));
cfg = config();
cfg.num_trials = 10;
cfg.initial_rank = 5;
cfg.max_iter = 500;
steps = [10 50 100 200 300 500];
status = [0 1 1 1 1 1; 0 0 1 1 1 1; 0 1 0 0 0 1];
timer = tic;
for scene = 1:size(status, 1)
    cfg.path_status = status(scene, :);
    for trial = 1:cfg.num_trials
        seed = cfg.random_seed + trial - 1;
        if scene == 1 && trial == 1
            [folder, fixed, core(2), stream] = main(1, cfg);
            disp(folder)
            sample = load(fullfile(folder, 'trial_001.mat'));
            Y = sample.Y;
            Omega = sample.Omega;
            truth = sample.truth;
            hist_b = sample.history;
        else
            rng(seed, 'twister');
            [Y, Omega, truth] = generate_signal(cfg);
            stream = rng;
            t = tic;
            [~, ~, ~, ~, hist_b, fixed] = vbcp_known_B(Y, cfg);
            core(2) = toc(t);
        end
        % 回到固定 B 抽样前，复现 A、C、D，再独立抽取原版 B。
        rng(stream);
        t = tic;
        initial{1} = complex_normal(cfg.NU, cfg.initial_rank);
        initial{3} = complex_normal(cfg.G, cfg.initial_rank);
        initial{4} = complex_normal(cfg.K, cfg.initial_rank);
        initial{2} = complex_normal(cfg.NB, cfg.initial_rank);
        [~, ~, ~, ~, hist_a, original] = vbcp(Y, cfg, initial);
        core(1) = toc(t);
        histories = {hist_a, hist_b};
        factors = {original(steps, :), fixed(steps, :)};
        file = sprintf('scene%d_trial%02d.mat', scene, trial);
        save(fullfile(folder, file), 'cfg', 'seed', 'Y', 'Omega', 'truth', ...
            'stream', 'initial', 'histories', 'factors', 'core', 'steps');
    end
    fprintf('Scene %d: %d fits, %.2f seconds elapsed\n', scene, 2 * trial, toc(timer))
end
elapsed = toc(timer);
save(fullfile(folder, 'index.mat'), 'elapsed', 'steps', 'status');
end
