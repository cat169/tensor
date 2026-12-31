function out = run_path_detection()
% 从项目根目录运行五场景配对实验，返回本批次目录。每个场景保存一次进度。
addpath('src')
previous = rng;
restore_rng = onCleanup(@() rng(previous));
cfg = config();
cfg.max_iter = 100;
cfg.num_trials = 5;
cfg.initial_rank = cfg.L;
cfg.prune_enable = true;
assert(isequal([cfg.prune_start cfg.prune_threshold cfg.prune_patience], [5 1000 3]))
scenarios = [1 1 1 1 1; 0 1 1 1 1; 1 1 1 1 0; 1 0 0 0 1; 0 1 1 1 0];
out = fullfile('results', ['detection_' datestr(now, 'yyyymmdd_HHMMSS_FFF')]);
assert(~isfolder(out))
mkdir(out)
save(fullfile(out, 'settings.mat'), 'cfg', 'scenarios')
% 不给两种 VB 传入信道真值或仿真信噪比。
fit = rmfield(cfg, {'path_status','ue_position','snr_db'});
offset = fit.ris_positions - fit.bs_position;
phi = 2 * pi * fit.spacing / fit.wavelength * (offset(2, :) ./ vecnorm(offset));
B = exp(1i * (0:fit.NB-1).' * phi);
samples = table();
paths = table();
columns = table();
curves = table();
trace = table();

%% 同一试验号跨场景、跨 SNR 复用随机序列
for scenario = 1:size(scenarios, 1)
    cfg.path_status = [0 scenarios(scenario, :)];
    for snr_db = -10:10:30
        cfg.snr_db = snr_db;
        for trial = 1:cfg.num_trials
            seed = cfg.random_seed + trial - 1;
            rng(seed, 'twister')
            [Y, ~, truth] = generate_signal(cfg);
            rng(seed + 10000, 'twister')
            for group = ["A" "B" "C"]
                key = table(scenario, snr_db, trial, seed, group);
                timer = tic;
                switch group
                    case "A"
                        [~, ~, ~, ~, h, S] = vbcp(Y, fit);
                    case "B"
                        [S, h] = oracle_als(Y, B, truth.path_ids, fit.max_iter);
                    case "C"
                        [~, ~, ~, ~, h, S] = vbcp_known_B(Y, fit, @init_known_B_ls);
                end
                seconds = toc(timer);
                % 计时外保存各轮因子，便于离线核查列身份与收敛。
                file = sprintf('S%d_%d_%d_%s.mat', scenario, snr_db, trial, group);
                save(fullfile(out, file), 'Y', 'truth', 'h', 'S', 'key', 'seconds')
                [m, p, c] = evaluate_path_detection(S(end, :), h.column_ids, h.scale, B, truth, group);
                m.seconds = seconds;
                m.actual_snr_db = truth.snr_db;
                m.noise_variance = truth.noise_variance;
                m.true_rank = numel(truth.path_ids);
                q = checkpoints(S, h.scale, truth.channel);
                m.nmse = q.nmse(end);
                samples = [samples; [key struct2table(m)]];
                paths = [paths; keyed(key, p)];
                columns = [columns; keyed(key, c)];
                curves = [curves; keyed(key, q)];
                if group ~= "B"
                    trace = [trace; keyed(key, precision_trace(h, fit))];
                end
            end
        end
    end
    writetable(samples, fullfile(out, 'samples.csv'))
    writetable(paths, fullfile(out, 'paths.csv'))
    writetable(columns, fullfile(out, 'columns.csv'))
    writetable(curves, fullfile(out, 'convergence.csv'))
    writetable(trace, fullfile(out, 'precision.csv'))
    write_summary(samples, out)
end
end

function T = keyed(key, values)
T = [repmat(key, height(values), 1) values];
end

function T = checkpoints(S, scale, H)
% 原始物理尺度整体 NMSE 包含所有虚警分量。
iteration = [1; 5; 10; 20; 30; 50; 100];
nmse = zeros(size(iteration));
retained_rank = zeros(size(iteration));
for j = 1:numel(iteration)
    [A, B, C, D] = S{iteration(j), :};
    X = scale * A * khatri_rao(D, C, B).';
    nmse(j) = norm(X(:) - H(:))^2 / norm(H(:))^2;
    retained_rank(j) = size(B, 2);
end
T = table(iteration, nmse, retained_rank);
end

function T = precision_trace(h, fit)
% 精度按原始列编号存储，剪枝当轮已删除列的精度不可用。
[iteration, column_id] = ndgrid(1:fit.max_iter, 1:fit.L);
deleted = false(size(iteration));
for t = 1:fit.max_iter
    if ~isempty(h.deleted_ids{t})
        deleted(t, h.deleted_ids{t}) = true;
    end
end
assert(isequal(reshape(find(~any(deleted, 1)), 1, []), h.column_ids))
assert(isequal(sum(~isnan(h.shared_precision), 2), h.rank))
assert(isequal(isnan(h.shared_precision), cumsum(deleted, 1) > 0))
relative = h.shared_precision ./ min(h.shared_precision, [], 2);
T = table(iteration(:), column_id(:), h.shared_precision(:), relative(:), deleted(:), ...
    h.rank(iteration(:)), h.noise_precision(iteration(:)), ...
    'VariableNames', {'iteration','column_id','precision','relative','deleted','retained_rank','noise_precision'});
end

function write_summary(T, out)
% 对 Oracle 仅报告误差与时间。S1 无负样本，虚警率不定义。
[G, U] = findgroups(T(:, {'scenario','snr_db','group'}));
U.nmse_db = 10 * log10(splitapply(@mean, T.nmse, G));
U.seconds = splitapply(@mean, T.seconds, G);
U.pd = splitapply(@sum, T.tp, G) ./ splitapply(@sum, T.tp + T.fn, G);
U.pfa = splitapply(@sum, T.fp, G) ./ splitapply(@sum, T.fp + T.tn, G);
U.p_rank = splitapply(@mean, T.rank_correct, G);
U.p_exact = splitapply(@mean, T.exact, G);
U{U.group == "B", {'pd','pfa','p_rank','p_exact'}} = nan(nnz(U.group == "B"), 4);
writetable(U, fullfile(out, 'summary.csv'))
end
