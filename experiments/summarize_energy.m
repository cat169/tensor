function summarize_energy(out)
% 从离线评分表统计配对性能、路径分布和门限灵敏度。
load(fullfile(out, 'decisions.mat'), 'decisions', 'samples', 'paths')
write = @(x, name) writetable(x, fullfile(out, name + ".csv"));
keys = {'scenario','snr_db','group'};
[G, U] = findgroups(samples(:, keys));
for name = ["nmse" "nmse50" "nmse90"]
    U.(name + "_db") = 10 * log10(splitapply(@mean, samples.(name), G));
end
db = 10 * log10(samples.nmse);
U.mean_db = splitapply(@mean, db, G);
U.median_db = splitapply(@median, db, G);
U.worst_db = splitapply(@max, db, G);
U.exact = splitapply(@mean, samples.exact, G);
U.residual = splitapply(@mean, samples.residual, G);
U.mean_seconds = splitapply(@mean, samples.seconds, G);
U.median_seconds = splitapply(@median, samples.seconds, G);
write(U, "summary")
p = paths(paths.actual == 1, :);
[G, U] = findgroups(p(:, [keys {'ris_id'}]));
U.nmse_db = 10 * log10(splitapply(@mean, p.path_nmse, G));
for name = ["penalty_A" "penalty_C" "penalty_D"]
    U.(name) = splitapply(@mean, p.(name), G);
end
write(U, "by_path")
for by_snr = 0:1
    fields = {'epsilon'};
    if by_snr
        fields = {'epsilon','snr_db'};
    end
    [G, U] = findgroups(decisions(:, fields));
    for name = ["tp" "fn" "fp" "tn"]
        U.(name) = splitapply(@sum, decisions.(name), G);
    end
    U.pd = U.tp ./ (U.tp + U.fn);
    U.miss = 1 - U.pd;
    U.pfa = U.fp ./ (U.fp + U.tn);
    U.rank_ok = splitapply(@mean, decisions.rank_ok, G);
    U.exact = splitapply(@mean, decisions.exact, G);
    U.nmse_db = 10 * log10(splitapply(@mean, decisions.nmse, G));
    write(U, "thresholds_" + string(by_snr))
end
P = paths(paths.group == "B", :);
U = table();
for subset = ["all" "15" "234"]
    select = subset == "all" | (ismember(P.ris_id, [1 5]) == (subset == "15"));
    for n = [-10:10:30 NaN]
        mask = select & (P.snr_db == n | isnan(n));
        pos = P.eta(mask & P.actual == 1);
        neg = P.eta(mask & P.actual == 0);
        row = table(subset, n);
        row.active_min = min(pos);
        row.inactive_max = max(neg);
        row.separated = min(pos) > max(neg);
        for level = [5 25 50 75 95]
            row.("active_p" + level) = prctile(pos, level);
            row.("inactive_p" + level) = prctile(neg, level);
        end
        U = [U; row];
    end
end
write(U, "distribution")
end
