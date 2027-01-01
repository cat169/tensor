function plot_results(out)
% 仅读取批次汇总 CSV，重新生成六张 300 dpi 图片。
data = readtable(fullfile(out, 'summary.csv'));
groups = unique(data.scene).';
colors = lines(numel(groups));
names = {'detection','nmse','ue','ris','delay','position'};
metrics = {'correct_rate','nmse_db','ue_rad','x_rad','delay_ns','rmse_m'};
bounds = {'','','ue_bound_rad','x_bound_rad','delay_bound_ns','peb_m'};
labels = {'Probability','NMSE (dB)','UE phase (rad)','RIS x phase (rad)','Delay (ns)','Position (m)'};
for i = 1:numel(names)
    fig = figure('Visible', 'off', 'Color', 'w', 'Position', [100 100 940 430]);
    panels = 1 + (i == 4) + 2 * (i == 1);
    tiledlayout(1, panels);
    for panel = 1:panels
        nexttile
        hold on
        metric = metrics{i};
        bound = bounds{i};
        label = labels{i};
        if i == 1
            fields = {'correct_rate','miss_rate','false_alarm_rate'};
            titles = {'Exact status','Miss','False alarm'};
            metric = fields{panel};
            title(titles{panel})
            ylim([0 1])
        elseif i == 4 && panel == 2
            metric = 'z_rad';
            bound = 'z_bound_rad';
            label = 'RIS z phase (rad)';
        end
        if ~isempty(bound)
            set(gca, 'YScale', 'log')
        end
        for j = 1:numel(groups)
            batch = sortrows(data(data.scene == groups(j), :), 'snr_db');
            values = batch.(metric);
            if all(isnan(values))
                continue
            end
            name = sprintf('S%d', groups(j));
            plot(batch.snr_db, values, '-o', 'Color', colors(j, :), 'DisplayName', name)
            if ~isempty(bound)
                suffix = ' sqrt(CRB)';
                if i == 6
                    suffix = ' PEB';
                end
                plot(batch.snr_db, batch.(bound), '--x', 'Color', colors(j, :), ...
                    'DisplayName', [name suffix])
            end
        end
        grid on
        xlabel('SNR (dB)')
        ylabel(label)
        legend('Location', 'best')
    end
    exportgraphics(fig, fullfile(out, [names{i} '.png']), 'Resolution', 300)
    close(fig)
end
end
