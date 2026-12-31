function plot_no_pruning(out)
% 从离线统计和轨迹输出四张图。显示下限仅用于能量图。
U = readtable(fullfile(out, 'summary.csv'), 'TextType', 'string');
R = readtable(fullfile(out, 'thresholds_1.csv'));
load(fullfile(out, 'settings.mat'), 'T', 'scenarios', 'fit')
colors = lines(5);
canvas = @() figure('Visible', 'off', 'Color', 'w', 'Position', [50 50 1200 720]);
f = canvas();
for i = 1:5
    subplot(2, 3, i)
    a = U(U.scenario == i & U.group == "A", :);
    b = U(U.scenario == i & U.group == "B", :);
    plot(a.snr_db, a.nmse_db, '-o', 'LineWidth', 2, 'MarkerSize', 8)
    hold on
    plot(b.snr_db, b.nmse_db, '--x', 'LineWidth', 1.5)
    title(sprintf('S%d', i))
    xlabel('SNR (dB)')
    ylabel('NMSE (dB)')
    grid on
end
legend('A pruning on','B pruning off','Location','southwest')
subplot(2, 3, 6)
for i = 1:5
    y = U.nmse_db(U.scenario == i);
    plot(-10:10:30, 1e6 * (y(2:2:end) - y(1:2:end)), '-o')
    hold on
end
grid on
title('B minus A')
xlabel('SNR (dB)')
ylabel('Difference (10^{-6} dB)')
legend('S1','S2','S3','S4','S5')
publish_plot(f, out, 'nmse.png')
cases = [2 -10 3; 2 10 3; 2 30 3; 4 -10 1; 4 30 1; 5 30 3];
for mode = 1:2
    f = canvas();
    for i = 1:size(cases, 1)
        subplot(2, 3, i)
        s = cases(i, 1);
        j = find(T.scenario == s & T.snr_db == cases(i, 2) & T.trial == cases(i, 3));
        load(fullfile(out, sprintf('energy_%03d_B.mat', j)), 'z')
        for l = 1:5
            style = '--';
            if scenarios(s, l)
                style = '-';
            end
            if mode == 1
                plot(0:100, max(z.eta_db(:, l), -150), style, 'Color', colors(l, :), 'LineWidth', 1.6)
                ylabel('Relative energy (dB)')
                ylim([-155 5])
            else
                semilogy(0:100, z.relative(:, l), style, 'Color', colors(l, :), 'LineWidth', 1.6)
                ylabel('Precision / minimum')
            end
            hold on
        end
        if mode == 2
            yline(fit.prune_threshold, 'k:', '1000', 'HandleVisibility', 'off')
        end
        title(sprintf('S%d   %d dB   trial %d', cases(i, :)))
        grid on
        xlabel('Iteration')
        if i == 1
            legend('RIS 1','RIS 2','RIS 3','RIS 4','RIS 5','Location','east')
        end
    end
    sgtitle('B   |   Solid: active      Dashed: absent')
    files = {'energy.png','precision.png'};
    publish_plot(f, out, files{mode})
end
f = canvas();
markers = {'o','s','d','+','x'};
for i = 1:5
    n = 10 * i - 20;
    v = R(R.snr_db == n & R.epsilon > 0, :);
    semilogx(v.epsilon, 100 * v.exact, 'Marker', markers{i}, 'MarkerSize', 21 - 3 * i, ...
        'Color', colors(i, :), 'DisplayName', sprintf('%d dB', n), 'LineWidth', 1.3)
    hold on
end
ylim([90 102])
xlim([5e-13 0.2])
grid on
legend('Location', 'southwest')
xlabel('Final relative energy threshold')
ylabel('Exact path set (%)')
title('All five SNR curves coincide (25 trials per SNR)')
publish_plot(f, out, 'threshold.png')
end

function publish_plot(f, out, file)
% 高清白底 PNG。
exportgraphics(f, fullfile(out, file), 'Resolution', 220)
close(f)
end
