function plot_long_factors(S,folder)
% 分别展示四维匹配误差和完整列空间主角度，每百轮一个点。
b=S(S.Group==1,:); c=S(S.Group==2,:);
names=["UE","BS","RIS","Delay"];
keys=[names;"LPA"+names];
files={'errors','angles'};
for p=1:2
    fig=figure('Visible','off','Color','white','Position',[50 50 1160 780]);
    tiledlayout(2,2,'Padding','compact','TileSpacing','compact')
    for j=1:4
        nexttile
        key=keys(p,j);
        plot(b.Round,b.(key),'-o',c.Round,c.(key),'--s','LineWidth',1.6,'MarkerSize',4)
        title(names(j)); xlabel('Iteration'); grid on
        xticks([100 300 600 900 1200 1500 1800 2000]); xlim([100 2000])
        legend('B','C','Location','best')
        if p==1
            set(gca,'YScale','log'); ylabel('Mean column error')
        else
            ylabel('Largest principal angle (deg)')
        end
    end
    exportgraphics(fig,fullfile(folder,[files{p} '.png']),'Resolution',130)
    close(fig)
end
end
