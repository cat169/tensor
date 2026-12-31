function plot_detection(out)
% 输入批次目录，绘制三类性能曲线和原始列编号的精度轨迹。
U = readtable(fullfile(out, 'performance.csv'), 'TextType', 'string');
R = readtable(fullfile(out, 'precision.csv'), 'TextType', 'string');
colors = lines(5);
styles = {'--o',':s','-^'};
labels = ["A VBCP" "B Oracle ALS" "C Proposed"];
groups = ["A" "B" "C"];
names = ["nmse_db" "p_exact" "pd" "pfa"];
ylab = ["NMSE (dB)" "Exact nonzero set" "Detection probability" "False alarm probability"];
files = ["nmse" "status" "rates"];
for fig = 1:3
    f = figure('Visible', 'off', 'Color', 'w', 'Position', [50 50 1400 690]);
    for i = 1:5
        for row = 1:(1 + (fig == 3))
            k = fig + row - 1;
            if fig == 3
                subplot(2, 5, i + 5 * (row - 1))
            else
                subplot(2, 3, i)
            end
            hold on
            for a = 1:3
                if k > 1 && a == 2
                    continue
                end
                x = U(U.scenario == i & U.group == groups(a), :);
                plot(x.snr_db, x.(names(k)), styles{a}, 'Color', colors(a, :), ...
                    'LineWidth', 1.7, 'DisplayName', labels(a))
            end
            grid on
            xticks(-10:10:30)
            xlabel('SNR (dB)')
            ylabel(ylab(k))
            title(sprintf('S%d', i))
            if k > 1
                ylim([-0.05 1.05])
            end
            if k == 4 && i == 1
                text(0, 0.5, 'No negatives')
            end
            if i == 1 && row == 1
                legend('Location', 'southwest')
            end
        end
    end
    exportgraphics(f, fullfile(out, files(fig) + ".png"), 'Resolution', 220)
    close(f)
end
% 同一场景对照正常删除、保留零列、低信噪比漏检和高信噪比虚警。
f = figure('Visible', 'off', 'Color', 'w', 'Position', [50 50 1100 720]);
for j = 1:4
    subplot(2, 2, j)
    g = ["C" "C" "A" "A"];
    n = [20 10 -10 30];
    x = R(R.scenario == 2 & R.trial == 2 & R.group == g(j) & R.snr_db == n(j), :);
    for l = 1:5
        y = x(x.column_id == l, :);
        semilogy(y.iteration, y.relative, 'Color', colors(l, :), 'LineWidth', 1.6)
        hold on
        for t = y.iteration(y.deleted == 1).'
            xline(t, ':', 'Color', colors(l, :), 'HandleVisibility', 'off')
        end
    end
    yline(1000, 'k--', 'HandleVisibility', 'off')
    grid on
    xlabel('Iteration')
    ylabel('Shared precision / minimum')
    title(sprintf('S2  trial 2   %s   %d dB', g(j), n(j)))
    legend('1','2','3','4','5','Location','eastoutside')
end
exportgraphics(f, fullfile(out, 'precision.png'), 'Resolution', 220)
close(f)
end
