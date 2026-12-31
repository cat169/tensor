function plot_array8(X,folder)
% 每轮跨试验均值，分别绘制整体性能和四维恢复曲线。
titles={'UE','BS','RIS','Delay'};
for page=1:3
    fig=figure('Visible','off','Color','white','Position',[50 50 1160 420*(1+(page>1))]);
    tiledlayout(1+(page>1),2,'Padding','compact','TileSpacing','compact')
    if page==1
        nexttile
        draw_groups(X(:,1),X(:,2:4))
        title('Channel reconstruction'); ylabel('NMSE (dB)')
        nexttile
        plot(X(:,1),100*X(:,5:7),'LineWidth',1.8)
        grid on; xlabel('Iteration'); ylabel('Trials (%)'); ylim([-2 102])
        title('C  |  Estimated rank'); legend('Correct','High','Low','Location','best')
        name='performance';
    else
        for f=1:4
            nexttile
            idx=10+6*(f-1)+3*(page-2)+(1:3);
            draw_groups(X(:,1),X(:,idx))
            title(titles{f})
            if page==2
                ylabel('Largest principal angle (deg)'); name='angles';
            else
                set(gca,'YScale','log'); ylabel('Mean column error'); name='errors';
            end
        end
    end
    exportgraphics(fig,fullfile(folder,[name '.png']),'Resolution',130)
    close(fig)
end
end

function draw_groups(x,y)
% 不同线型区分重叠的 B、C 轨迹。
plot(x,y(:,1),'-',x,y(:,2),'-',x,y(:,3),'--','LineWidth',1.6)
grid on; xlabel('Iteration'); legend('A','B','C','Location','best')
end
