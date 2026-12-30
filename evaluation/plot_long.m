function plot_long(S,folder)
% 百轮采样。精度比跨数量级，B、C 分图使用对数纵轴。
b=S(S.Group==1,:); c=S(S.Group==2,:);
x=b.Round;
fig=figure('Visible','off','Color','white','Position',[50 50 1200 800]);
tiledlayout(2,2,'TileSpacing','compact','Padding','compact')
nexttile
plot(x,100*[c.Correct c.High c.Low],'-o','LineWidth',1.6,'MarkerSize',4)
title('C   |   Rank estimation'); ylabel('Trials (%)'); ylim([-3 103])
legend('Correct','Over','Under','Location','east')
nexttile
plot(x,b.NMSE,'-o',x,c.NMSE,'--s','LineWidth',1.6,'MarkerSize',4)
title('Reconstruction'); ylabel('NMSE (dB)'); legend('B','C','Location','best')
for g=1:2
    nexttile
    d=S(S.Group==g,:);
    semilogy(x,[d.Median d.P90 d.P95],'-o','LineWidth',1.6,'MarkerSize',4)
    title([char(65+g) '   |   Precision ratio'])
    ylabel('max(\lambda) / min(\lambda)')
    legend('Median','P90','P95','Location','best')
end
for ax=findall(fig,'Type','axes').'
    grid(ax,'on'); xlabel(ax,'Iteration'); xlim(ax,[100 2000]);
    xticks(ax,[100 300 600 900 1200 1500 1800 2000]);
    ax.FontSize=11;
end
exportgraphics(fig,fullfile(folder,'curves.png'),'Resolution',150);
close(fig)
end
