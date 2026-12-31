function plot_oracle(T,V,steps,folder)
% 六个固定检查点，B 曲线使用离线联合匹配后的 RIS 估计。
for g=1:4
    for j=1:numel(steps)
        d=T(T.Round==steps(j) & T.Group==g,:);
        nmse(j,g)=10*log10(mean(d.Linear));
        correct(j,g)=100*mean(d.Rank==d.Truth);
        err(j,g,:)=mean(d{:,8:11},1);
    end
end
labels={'A: RIS only','B: joint fit','C: oracle, fixed','D: oracle, pruning'};
fig=figure('Visible','off','Color','white','Position',[50 50 1240 1080]);
tiledlayout(3,2,'TileSpacing','compact','Padding','compact')
titles={'RIS reconstruction','Retained rank','UE','BS','RIS configuration','Delay'};
for j=1:6
    nexttile
    if j==1
        y=nmse; unit='NMSE (dB)';
    elseif j==2
        y=correct; unit='Correct (%)';
    else
        y=err(:,:,j-2); unit='Mean column error';
    end
    semilogx(steps,y(:,1),'-o',steps,y(:,2),'-s',steps,y(:,3),'-^',steps,y(:,4),'--d','LineWidth',1.5)
    xticks(steps); xticklabels(string(steps)); xlim([steps(1) steps(end)])
    title(titles{j}); grid on; xlabel('Iteration'); ylabel(unit)
    if j>2
        set(gca,'YScale','log')
    elseif j==2
        ylim([-2 102])
    else
        legend(labels,'Location','best')
    end
end
exportgraphics(fig,fullfile(folder,'curves.png'),'Resolution',130)
close(fig)
fig=figure('Visible','off','Color','white','Position',[50 50 1050 440]);
tiledlayout(1,2)
nexttile
plot(V.Trial,V.RIS_SNR,'.'); title('After oracle subtraction')
xlabel('Trial'); ylabel('RIS SNR (dB)'); grid on
nexttile
hold on
for g=2:4
    d=T(T.Round==steps(end) & T.Group==g,:);
    stairs(sort(d.NMSE),(1:height(d))/height(d),'LineWidth',1.6)
end
legend(labels(2:4),'Location','best'); grid on
title('Final RIS reconstruction'); xlabel('NMSE (dB)'); ylabel('Empirical CDF')
exportgraphics(fig,fullfile(folder,'distribution.png'),'Resolution',130)
close(fig)
end
