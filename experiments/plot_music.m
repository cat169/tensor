function plot_music(out)
% 输入对比目录，生成四张误差图与含边界和竞争峰的二维归一化谱图。
U = readtable(fullfile(out, 'rmse_snr_db.csv'));
V = readtable(fullfile(out, 'rmse_snr_db_ris.csv'));
titles = {'UE spatial phase','Cascaded delay','Equivalent distance','RIS horizontal phase','RIS vertical phase'};
units = {'rad','ns','m','rad','rad'};
fields = {'ue_error','delay_ns','range_m','x_wrapped','z_wrapped'};
files = {'ue','delay','ris'};
colors = lines(5);
canvas = @() figure('Visible', 'off', 'Color', 'w', 'Position', [40 40 1160 540]);
for j = 1:3
    f = canvas();
    parts = {1, [2 3], [4 5]};
    k = 0;
    for m = parts{j}
        k = k + 1;
        subplot(1, numel(parts{j}), k)
        for l = 1:5
            x = V(V.ris == l, :);
            semilogy(x.snr_db, x.(fields{m}), '-o', 'LineWidth', 1.4, 'Color', colors(l, :))
            hold on
        end
        semilogy(U.snr_db, U.(fields{m}), 'k--s', 'LineWidth', 2)
        title(titles{m})
        ylabel(['RMSE (' units{m} ')'])
        xlabel('SNR (dB)')
        xticks(-10:10:30)
        grid on
        legend('RIS 1','RIS 2','RIS 3','RIS 4','RIS 5','Pooled','Location','southwest')
    end
    save_plot(f, out, files{j})
end
f = canvas();
semilogy(U.snr_db, U.coarse_error, '-o', 'LineWidth', 2)
hold on
semilogy(U.snr_db, U.single_error, '-s', 'LineWidth', 2, 'MarkerSize', 10)
semilogy(U.snr_db, U.uv_error, '--x', 'LineWidth', 1.6)
legend('Coarse grid','First peak refined','Best of three','Location','southwest')
xticks(-10:10:30)
xlabel('SNR (dB)')
ylabel('2D direction cosine RMSE')
title('RIS direction recovery | refined curves overlap')
grid on
save_plot(f, out, 'direction')
%% 加密网格仅用于显示，峰坐标均来自已保存结果。
load(fullfile(out, 'settings.mat'), 'cfg', 'base', 'T')
D = readtable(fullfile(out, 'diagnostics.csv'));
f = canvas();
cases = [1 30 1 5; 3 10 2 2];
for k = 1:2
    a = cases(k, :);
    j = find(T.scenario == a(1) & T.snr_db == a(2) & T.trial == a(3));
    l = a(4);
    d = D(D.scenario == a(1) & D.snr_db == a(2) & D.trial == a(3) & D.ris == l, :);
    file = sprintf('trial_%03d.mat', j);
    load(fullfile(out, file), 'info')
    load(fullfile(base, file), 'S', 'Omega')
    r = info.ris{l};
    y = S{end, 3}(:, l);
    y = y / norm(y);
    axis_grid = linspace(-1, 1, 401);
    [x, z] = meshgrid(axis_grid);
    [ix, iz] = ndgrid(0:cfg.Nx-1, 0:cfg.Nz-1);
    idx = find(x.^2 + z.^2 <= 1);
    score = nan(size(x));
    for start = 1:8192:numel(idx)
        ii = idx(start:min(end, start + 8191));
        phi = r.mu + (2 * pi * cfg.spacing / cfg.wavelength) * [x(ii).'; z(ii).'];
        H = Omega(:, :, l).' * exp(1i * [ix(:) iz(:)] * phi);
        score(ii) = abs(y' * H).^2 ./ sum(abs(H).^2, 1);
    end
    subplot(1, 2, k)
    imagesc(axis_grid, axis_grid, score, 'AlphaData', isfinite(score))
    axis xy equal
    hold on
    caxis([0 1])
    colorbar
    theta = linspace(0, 2 * pi, 501);
    plot(cos(theta), sin(theta), 'k-', 'HandleVisibility', 'off')
    plot(r.coarse(1, :), r.coarse(2, :), 'ks', 'MarkerSize', 11, 'LineWidth', 1.5)
    plot(r.refined(1, :), r.refined(2, :), 'wx', 'MarkerSize', 9, 'LineWidth', 2)
    plot(d.true_x, d.true_z, 'rp', 'MarkerSize', 13, 'LineWidth', 1.5)
    plot(r.uv(1), r.uv(2), 'ko', 'MarkerSize', 17, 'LineWidth', 1.5)
    xlim([-1.1 1.1])
    ylim([-1.1 1.1])
    xlabel('u_x')
    ylabel('u_z')
    title(sprintf('S%d | %d dB | trial %d | RIS %d', a))
    legend({'Coarse','Refined','Truth','Selected'},'Location','southoutside','Orientation','horizontal')
end
sgtitle('Normalized MUSIC score S | typical and competing peaks')
save_plot(f, out, 'spectrum')
end

function save_plot(f, out, name)
% 统一高清 PNG 输出。
exportgraphics(f, fullfile(out, [name '.png']), 'Resolution', 240)
close(f)
end
