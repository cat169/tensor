function analyze_als_comparison(out)
% 对指定批次进行离线统计，保留原始 CSV 及全部样本。
root = fileparts(fileparts(mfilename('fullpath')));
previous = path;
restore = onCleanup(@() path(previous));
addpath(fullfile(root, 'src'));
S = readtable(fullfile(out, 'samples.csv'));
P = readtable(fullfile(out, 'paths.csv'));
H = readtable(fullfile(out, 'convergence.csv'));
levels = unique(S.snr_db);
steps = [1 2 5 10 20 50 100];
k = 0;
j = 0;
u = 0;
for i = 1:numel(levels)
    snr = levels(i);
    for g = 1:4
        tag = char(64 + g);
        s = S(S.snr_db == snr & strcmp(S.algorithm, tag), :);
        p = P(P.snr_db == snr & strcmp(P.algorithm, tag), :);
        h = H(H.snr_db == snr & strcmp(H.algorithm, tag), :);
        assert(height(s) == 10 && height(p) == 50 && height(h) == 1000)
        k = k + 1;
        db = 10 * log10(s.nmse);
        all_rows(k, :) = [snr g 10 * log10(mean(s.nmse)) mean(db) median(db) max(db) ...
            mean(s.seconds) median(s.seconds) mean(p.error_A) mean(p.error_C) mean(p.error_D)];
        for l = 1:5
            q = p(p.ris == l, :);
            j = j + 1;
            path_rows(j, :) = [snr g l 10 * log10(mean(q.nmse)) mean(q.error_A) ...
                mean(q.error_C) mean(q.error_D)];
        end
        for t = steps
            q = h(h.iteration == t, :);
            u = u + 1;
            conv_rows(u, :) = [snr g t 10 * log10(mean(q.nmse)) ...
                mean(sqrt(q.relative_residual_sq)) mean(q.relative_residual_sq)];
        end
        overall(i, g) = all_rows(k, 3);
        for l = 1:5
            by_path(i, g, l) = 10 * log10(mean(p.nmse(p.ris == l)));
        end
        middle(i, g) = 10 * log10(mean(p.nmse(ismember(p.ris, 2:4))));
        for t = 1:100
            curves(t, g, i) = 10 * log10(mean(h.nmse(h.iteration == t)));
        end
    end
end
write_stats(all_rows, {'SNR','Group','LinearMeanDB','MeanDB','MedianDB','WorstDB', ...
    'MeanSeconds','MedianSeconds','ErrorA','ErrorC','ErrorD'}, out, 'overall.csv')
write_stats(path_rows, {'SNR','Group','RIS','NMSEdB','ErrorA','ErrorC','ErrorD'}, out, 'by_path.csv')
write_stats(conv_rows, {'SNR','Group','Round','NMSEdB','MeanResidual','MeanSquaredResidual'}, out, 'checkpoints.csv')
plot_als_results(out, levels, overall, by_path, middle, curves)
audit_als_results(out, levels)
end

function write_stats(rows, names, out, file)
% 与原始 CSV 保持相同算法字母标记。
T = array2table(rows, 'VariableNames', names);
T.Group = categorical(T.Group, 1:4, {'A','B','C','D'});
writetable(T, fullfile(out, file))
end
