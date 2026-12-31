function los_statistics(T,D,P,thresholds,folder)
% 检出与列辨识分开统计；没有有效列时峰值为负无穷。
a=T(T.Present==0,:);
b=T(T.Present==1,:);
for i=1:numel(thresholds)
    h=thresholds(i);
    fa=a.Peak>=h;
    detected=b.Peak>=h;
    correct=detected & b.Hit;
    rates(i,:)=[h mean(fa) mean(~detected) mean(correct) mean(detected & ~b.Hit) ...
        mean([~fa;detected]) mean([~fa;correct])];
end
R=array2table(rates,'VariableNames',{'Threshold','FalseAlarm','Miss','CorrectLoS','WrongColumn','DetectionAccuracy','JointAccuracy'});
writetable(R,fullfile(folder,'thresholds.csv'));
names={'LoS','RIS','Unmatched','AbsentPeak','PresentPeak','RIS_Absent','RIS_Present','Unmatched_Absent','Unmatched_Present'};
sets={D.Eta(D.Path==0),D.Eta(D.Path>0),D.Eta(D.Path<0),a.Peak,b.Peak, ...
    D.Eta(D.Path>0 & ~D.Present),D.Eta(D.Path>0 & D.Present), ...
    D.Eta(D.Path<0 & ~D.Present),D.Eta(D.Path<0 & D.Present)};
for i=1:numel(sets)
    x=sets{i};
    y=x(isfinite(x));
    values=nan(1,7);
    if numel(y)>0
        values=[mean(y) prctile(y,[0 5 50 90 95 100])];
    end
    dist(i,:)=[names(i) {numel(x),numel(y)} num2cell(values)];
end
writetable(cell2table(dist,'VariableNames',{'Class','Count','Scored','Mean','Min','P05','Median','P90','P95','Max'}),fullfile(folder,'eta.csv'));
k=0;
for present=0:1
    d=T(T.Present==present,:);
    stats(present+1,:)=[present 10*log10(mean(d.Linear)) mean(d.Rank==d.Truth) ...
        mean(d.Rank<d.Truth) mean(d.Rank>d.Truth) mean(d{:,12:15},1) mean(d.SNR) ...
        sum(d.BadRate) sum(d.Paired)];
    p=P(P.Present==present,:);
    for l=unique(p.Path).'
        v=p(p.Path==l,:);
        k=k+1;
        power(k,:)=[present l mean(v.ChannelPower) mean(v.RxPower) ...
            10*log10(mean(v.RxPower)) mean(v{:,6:9},1)];
    end
end
S=array2table(stats,'VariableNames',{'Present','NMSE','Correct','Low','High','UE','BS','RIS','Delay','SNR','BadRateCount','PairedCount'});
W=array2table(power,'VariableNames',{'Present','Path','ChannelPower','RxPower','RxDB','UE','BS','RIS','Delay'});
W.GapDB=W.RxDB(W.Path==0)-W.RxDB;
writetable(W,fullfile(folder,'power.csv'));
writetable(S,fullfile(folder,'performance.csv'));
writetable(groupsummary(T,{'Present','Rank'}),fullfile(folder,'ranks.csv'));
% 多条 RIS 功率按单路径线性功率求和，不含相干交叉项。
gap=10*log10(W.RxPower(W.Path==0)/sum(W.RxPower(W.Path>0 & W.Present==1)));
writetable(array2table([mean(b.Hit) sum(~isfinite(b.TrueEta)) gap],...
    'VariableNames',{'CandidateAccuracy','NoScoredLoS','GapToSumDB'}),fullfile(folder,'candidate.csv'));
fig=figure('Visible','off','Color','white','Position',[50 50 1200 800]);
tiledlayout(2,2,'Padding','compact','TileSpacing','compact')
nexttile
hold on
for i=1:3
    y=sort(sets{i}(isfinite(sets{i})));
    if numel(y)>0
        stairs(y,(1:numel(y))/numel(y),'LineWidth',1.7,'DisplayName',names{i})
    end
end
legend('Location','best'); xlabel('\eta'); ylabel('Empirical CDF'); grid on
title('Nonzero columns by matched class')
nexttile
plot(a.Trial,a.Peak,'o',b.Trial,b.TrueEta,'.','MarkerSize',6)
legend('No LoS: max','LoS: matched','Location','best')
xlabel('Trial'); ylabel('\eta'); title('Paired scores'); grid on
nexttile
plot(R.Threshold,100*[R.FalseAlarm R.Miss R.CorrectLoS R.WrongColumn],'-o','LineWidth',1.5)
legend('False alarm','Miss','Correct LoS','Wrong column','Location','best')
xlabel('Threshold'); ylabel('Rate (%)'); ylim([-3 103]); grid on
title('Fixed thresholds')
nexttile
bar(W.Path(W.Present==1),W.RxDB(W.Present==1))
xticks(0:5); xticklabels({'LoS','RIS 1','RIS 2','RIS 3','RIS 4','RIS 5'})
ylabel('Mean power (dB)'); title('Per-path received pilot power'); grid on
exportgraphics(fig,fullfile(folder,'curves.png'),'Resolution',140)
close(fig)
end
