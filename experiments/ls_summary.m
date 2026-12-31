function ls_summary(S, R, D, first, folder)
% 正式算法与独立随机敏感性诊断分表，不选最优重启。
k = 0;
for scene = 1:3
    for g = 1:3
        mask = S.Scene == scene & S.Group == g;
        x = S(mask, :);
        k = k + 1;
        absent = sum(5 - x.TruthRank);
        rows(k, :) = [scene g 10 * log10(mean(x.Linear)) mean(x.NMSE) median(x.NMSE) ...
            max(x.NMSE) mean(x.Rank == x.TruthRank) mean(x.Exact) ...
            sum(x.FalseAlarm) / absent sum(x.Miss) / sum(x.TruthRank) ...
            mean(x.ErrA) mean(x.ErrC) mean(x.ErrD) sum(x.Swap) sum(x.Mixed) ...
            mean(R.Total(mask)) mean(R.Offline(mask))];
    end
end
T = array2table(rows, 'VariableNames', {'Scene','Group','LinearMeanDB','MeanDB','MedianDB', ...
    'WorstDB','RankCorrect','Exact','FalseRate','MissRate','ErrA','ErrC','ErrD', ...
    'Swaps','Mixed','TotalSeconds','OfflineSeconds'});
writetable(T, fullfile(folder, 'summary.csv'));
fig = figure('Visible', 'off', 'Color', 'white', 'Position', [50 50 1200 760]);
tiledlayout(2, 2, 'Padding', 'compact', 'TileSpacing', 'compact')
nexttile
bar(reshape(T.LinearMeanDB, 3, 3).')
legend('A: free','B: fixed','C: fixed + LS','Location','best')
xlabel('Scene')
ylabel('NMSE (dB)')
title('Linear mean, 10 trials per scene')
grid on
nexttile
hold on
for j = 1:4
    x = S(S.Group == 4 & S.Scene == first(j, 1) & S.Trial == first(j, 2), :);
    counts(j, :) = [first(j, :) sum(~x.Swap & ~x.Other) sum(x.Swap) sum(x.Other) ...
        sum(x.Mixed) 10 * log10(mean(x.Linear)) mean(x.NMSE) median(x.NMSE) max(x.NMSE)];
    plot(j * ones(height(x), 1), x.NMSE, 'o')
end
xticks(1:4)
xticklabels({'S1-01','S1-02','S3-01','S3-02'})
ylabel('NMSE (dB)')
title('Random initializations on fixed observations')
grid on
U = array2table(counts, 'VariableNames', {'Scene','Trial','Normal','Swap','Other','Mixed', ...
    'LinearMeanDB','MeanDB','MedianDB','WorstDB'});
writetable(U, fullfile(folder, 'sensitivity_summary.csv'));
for metric = ["NMSE" "Rank"]
    nexttile
    hold on
    for scene = 1:3
        x = D(D.Group == 3 & D.Scene == scene, :);
        rounds = unique(x.Round);
        if metric == "NMSE"
            y = 10 * log10(mean(reshape(x.Linear, numel(rounds), []), 2));
        else
            y = mean(reshape(x.Rank, numel(rounds), []), 2);
        end
        plot(1:numel(rounds), y, '-o', 'LineWidth', 1.5)
    end
    xticks(1:numel(rounds))
    xticklabels(string(rounds))
    xlabel('Iteration (selected checkpoints)')
    title("C: " + metric)
    legend('Scene 1','Scene 2','Scene 3','Location','best')
    grid on
end
exportgraphics(fig, fullfile(folder, 'comparison.png'), 'Resolution', 140)
close(fig)
end
