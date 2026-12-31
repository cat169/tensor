function plot_als_results(out, levels, overall, by_path, middle, curves)
% 固定配色和线型，仅输出四幅三百 DPI 的 PNG。
files = {'channel','ris15','ris234','convergence'};
for page = 1:4
    fig = figure('Visible', 'off', 'Color', 'white', 'Position', [50 50 1080 600]);
    if page == 1
        draw_panel(levels, overall, 'SNR (dB)', 'Channel reconstruction', true)
    elseif page == 2
        tiledlayout(1, 2, 'TileSpacing', 'compact')
        for l = [1 5]
            nexttile
            draw_panel(levels, by_path(:, :, l), 'SNR (dB)', sprintf('RIS %d', l), l == 1)
        end
    elseif page == 3
        draw_panel(levels, middle, 'SNR (dB)', 'Mean path NMSE: RIS 2, 3 and 4', true)
    else
        fig.Position = [50 50 1200 850];
        tiledlayout(2, 2, 'TileSpacing', 'compact')
        for i = [1 2 3 5]
            nexttile
            draw_panel(1:100, curves(:, :, i), 'Iteration', sprintf('SNR = %d dB', levels(i)), i == 1)
        end
    end
    exportgraphics(fig, fullfile(out, [files{page} '.png']), 'Resolution', 300)
    close(fig)
end
end

function draw_panel(x, y, label, heading, show_legend)
colors = [0.16 0.31 0.64; 0.86 0.35 0.07; 0.04 0.53 0.43; 0.59 0.19 0.57];
styles = {'-o','--s','-^',':d'};
hold on
for g = 1:4
    marks = 1:numel(x);
    if numel(x) > 5
        marks = g:9:numel(x);
    end
    plot(x, y(:, g), styles{g}, 'Color', colors(g, :), 'LineWidth', 1.9, ...
        'MarkerIndices', marks, 'MarkerSize', 6)
end
grid on
set(gca, 'FontSize', 12)
xlabel(label)
ylabel('NMSE (dB)')
title(heading)
xlim([min(x) max(x)])
if numel(x) == 5
    xticks(x)
end
if show_legend
    legend('A  VBCP','B  Independent ALS','C  Joint ALS','D  Fixed-B VBCP','Location','best')
end
end
