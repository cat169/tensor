function analyze_known_pair(folder)
% 仅加载已保存的 30 个样本，生成两算法的检查点与逐列记录。
root = fileparts(fileparts(mfilename('fullpath')));
old = path;
restore = onCleanup(@() path(old));
addpath(root, fullfile(root, 'src'));
load(fullfile(folder, 'index.mat'), 'status', 'elapsed');
cfg = config();
offset = cfg.ris_positions - cfg.bs_position;
phi = 2 * pi * cfg.spacing / cfg.wavelength * offset(2, :) ./ sqrt(sum(offset.^2, 1));
B = exp(1i * (0:cfg.NB - 1).' * phi);
gram = B' * B;
corr = abs(gram) ./ (vecnorm(B).' * vecnorm(B));
noise_gain = real(diag(gram \ eye(cfg.L)));
disp(corr)
disp([svd(B) noise_gain])
disp(cond(B))
save(fullfile(folder, 'geometry.mat'), 'B', 'corr', 'noise_gain');
k = 0;
j = 0;
u = 0;
for scene = 1:size(status, 1)
    for trial = 1:10
        name = sprintf('scene%d_trial%02d.mat', scene, trial);
        load(fullfile(folder, name), 'cfg', 'truth', 'histories', 'factors', 'core', 'steps', 'seed');
        active = logical(cfg.path_status(2:end));
        for g = 1:2
            timer = tic;
            start_row = k + 1;
            H = histories{g};
            deletion = nan(1, cfg.initial_rank);
            for i = 1:cfg.max_iter
                deletion(H.deleted_ids{i}) = i;
            end
            for t = 1:numel(steps)
                i = steps(t);
                F = factors{g}(t, :);
                lambda = H.shared_precision(i, :);
                ids = find(isfinite(lambda));
                if i == cfg.max_iter
                    ids = H.column_ids;
                end
                [v, map, err, best] = known_score(F, H.scale, ids, B, truth, g == 2);
                detected = map.' > 0;
                hit = detected(active);
                extra = H.rank(i) - nnz(detected);
                exact = isequal(active, detected) && extra == 0;
                rel = lambda / min(lambda);
                k = k + 1;
                samples(k, 1:37) = [scene trial seed g i v 10 * log10(v) H.rank(i) sum(active) ...
                    exact extra sum(~hit) sum(detected & ~active) mean(err, 1) ...
                    mean(err(hit, :), 1) mean(best, 1) min(deletion) max(deletion) ...
                    max(rel) H.noise_precision(i) H.noise_precision(i) * truth.noise_variance ...
                    active detected];
                for l = 1:cfg.initial_rank
                    j = j + 1;
                    columns(j, :) = [scene trial g i l lambda(l) rel(l) deletion(l)];
                    if i == cfg.max_iter
                        ie = nan(1, 6);
                        if active(l)
                            p = find(truth.path_ids == l);
                            ie = [err(p, :) best(p, :)];
                        end
                        norms = nan(1, 3);
                        original = 0;
                        if detected(l)
                            original = ids(map(l));
                            norms = cellfun(@(x) norm(x(:, map(l))), F([1 3 4]));
                        end
                        u = u + 1;
                        paths(u, :) = [scene trial g l active(l) detected(l) original ie norms];
                    end
                end
            end
            samples(start_row:k, 38) = core(g);
            samples(start_row:k, 39) = toc(timer);
        end
    end
end
names = ["Scene" "Trial" "Seed" "Group" "Round" "Linear" "NMSE" "Rank" "TruthRank" ...
    "Exact" "Extra" "Miss" "FalseAlarm" "ErrA" "ErrC" "ErrD" "HitA" "HitC" "HitD" ...
    "BestA" "BestC" "BestD" "First" "Last" "Ratio" "Gamma" "GammaRatio" ...
    "True" + string(1:5) "Detected" + string(1:5) "Core" "Offline"];
S = array2table(samples, 'VariableNames', names);
P = array2table(paths, 'VariableNames', {'Scene','Trial','Group','RIS','Active','Detected', ...
    'Original','ErrA','ErrC','ErrD','BestA','BestC','BestD','NormA','NormC','NormD'});
C = array2table(columns, 'VariableNames', {'Scene','Trial','Group','Round','Column','Lambda','Relative','DeletedAt'});
writetable(S, fullfile(folder, 'samples.csv'));
writetable(P, fullfile(folder, 'paths.csv'));
writetable(C, fullfile(folder, 'precision.csv'));
known_summary(S, P, folder);
disp(elapsed)
end
