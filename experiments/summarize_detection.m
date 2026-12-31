function summarize_detection(out)
% 从批次目录汇总整体误差、检测、方向误差与收敛，输出 CSV。
read = @(name) readtable(fullfile(out, name + ".csv"), 'TextType', 'string');
write = @(x, name) writetable(x, fullfile(out, name + ".csv"));
T = read("samples");
P = read("paths");
V = read("convergence");
R = read("precision");
U = read("summary");
keys = {'scenario','snr_db','group'};
[G, ids] = findgroups(T(:, keys));
assert(isequal(ids, U(:, keys)) && all(isnan(U.pfa(U.scenario == 1))))
db = 10 * log10(T.nmse);
U.mean_db = splitapply(@mean, db, G);
U.median_db = splitapply(@median, db, G);
U.worst_db = splitapply(@max, db, G);
U.median_seconds = splitapply(@median, T.seconds, G);
U.miss = 1 - U.pd;
U.effective_rank_correct = splitapply(@mean, T.effective_rank_correct, G);
U.hard_known = splitapply(@(x) nnz(isfinite(x)), T.hard_exact, G);
U.hard_exact_known = splitapply(@(x) mean(x, 'omitnan'), T.hard_exact, G);
U{U.group == "B", end - 2:end} = NaN;
U.gain_over_A = repelem(U.nmse_db(U.group == "A"), 3) - U.nmse_db;
U.gap_to_oracle = U.nmse_db - repelem(U.nmse_db(U.group == "B"), 3);
[G, ids] = findgroups(P(:, keys));
assert(isequal(ids, U(:, keys)))
for name = ["err_A" "err_C" "err_D" "penalty_A" "penalty_C" "penalty_D"]
    U.(name) = splitapply(@(x) mean(x, 'omitnan'), P.(name), G);
end
write(U, "performance")
P = P(P.group ~= "B", :);
[G, W] = findgroups(P(:, [keys {'ris_id'}]));
W.positive = splitapply(@sum, P.actual, G);
W.tp = splitapply(@sum, P.actual .* P.effective, G);
W.fp = splitapply(@sum, (1 - P.actual) .* P.effective, G);
W.pd = W.tp ./ W.positive;
W.pfa = W.fp ./ (5 - W.positive);
write(W, "per_ris")
[G, W] = findgroups(V(:, [keys {'iteration'}]));
W.nmse_db = 10 * log10(splitapply(@mean, V.nmse, G));
W.mean_rank = splitapply(@mean, V.retained_rank, G);
write(W, "trajectory")
R = R(ismember(R.iteration, V.iteration), :);
[G, W] = findgroups(R(:, [keys {'iteration','column_id'}]));
W.mean_precision = splitapply(@(x) mean(x, 'omitnan'), R.precision, G);
W.mean_relative = splitapply(@(x) mean(x, 'omitnan'), R.relative, G);
W.deleted = splitapply(@sum, R.deleted, G);
W.mean_noise_precision = splitapply(@mean, R.noise_precision, G);
write(W, "precision_summary")
end
