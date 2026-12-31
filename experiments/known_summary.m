function known_summary(S, P, folder)
% 成功匹配条件误差按命中路径汇总，未发生的条件以 NaN 表示。
k = 0;
u = 0;
for scene = 1:3
    for g = 1:2
        x = S(S.Scene == scene & S.Group == g & S.Round == 500, :);
        p = P(P.Scene == scene & P.Group == g, :);
        hit = p.Active & p.Detected;
        k = k + 1;
        summary(k, :) = [scene g 10 * log10(mean(x.Linear)) mean(x.NMSE) ...
            mean(x.Rank == x.TruthRank) mean(x.Rank > x.TruthRank) ...
            mean(x.Rank < x.TruthRank) mean(x.Exact) sum(x.Rank == (1:5), 1) ...
            mean(x{:,14:16}, 1) mean(p{hit,8:10}, 1) mean(x{:,20:22}, 1) ...
            mean(x.Core) median(x.Core) prctile(x.Core, 95) mean(x.Offline) ...
            mean(x.GammaRatio) median(x.Ratio)];
        for l = 1:5
            d = p(p.RIS == l, :);
            on = logical(d.Active);
            u = u + 1;
            detection(u, :) = [scene g l mean(d.Detected(on)) mean(d.Detected(~on)) ...
                mean(~d.Detected(on)) mean(d{on,8:10}, 1) mean(d{on & d.Detected,8:10}, 1)];
        end
    end
end
T = array2table(summary, 'VariableNames', {'Scene','Group','LinearMeanDB','MeanDB', ...
    'Correct','High','Low','Exact','R1','R2','R3','R4','R5','ErrA','ErrC','ErrD', ...
    'HitA','HitC','HitD','BestA','BestC','BestD','CoreMean','CoreMedian','CoreP95', ...
    'OfflineMean','GammaRatioMean','RatioMedian'});
D = array2table(detection, 'VariableNames', {'Scene','Group','RIS','Detection','FalseAlarm', ...
    'Miss','ErrA','ErrC','ErrD','HitA','HitC','HitD'});
writetable(T, fullfile(folder, 'summary.csv'));
writetable(D, fullfile(folder, 'detection.csv'));
end
