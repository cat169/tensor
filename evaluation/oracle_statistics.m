function oracle_statistics(T,P,V,L,steps,folder)
% 统计量按样本计算；NMSE 先在线性域聚合，功率使用线性单位。
labels={'All','HighEta','UnderB','Both','Neither'};
names='ABCD';
h={'Mean','Median','P90','P95','Worst'};
k=0; u=0; j=0;
for i=steps
    for g=1:4
        d=T(T.Round==i & T.Group==g,:);
        masks=[true(height(d),1) d.HighEta d.UnderB d.HighEta & d.UnderB ~d.HighEta & ~d.UnderB];
        for a=1:numel(labels)
            x=d(logical(masks(:,a)),:);
            if height(x)==0
                continue
            end
            id={labels{a},names(g),i,height(x)};
            u=u+1;
            rates(u,:)=[id {mean(x.Rank==x.Truth),mean(x.Rank>x.Truth),mean(x.Rank<x.Truth)}];
            for key=["Linear","UE","BS","RIS","Delay","Ratio","Rank"]
                k=k+1;
                stat=describe(x.(key));
                metric=char(key);
                if key=="Linear"
                    stat=10*log10(stat);
                    metric='NMSE';
                end
                summary(k,:)=[id {metric} num2cell(stat)];
            end
            if g==2
                b=L(L.Round==i & ismember(L.Trial,x.Trial),:);
                for key=["RawLinear","EtaLinear"]
                    k=k+1;
                    summary(k,:)=[id {char(erase(key,"Linear")+"NMSE")} num2cell(10*log10(describe(b.(key))))];
                end
            end
        end
    end
end
for g=1:4
    for l=unique(P.Path).'
        x=P(P.Group==g & P.Path==l,:);
        for key=["UE","BS","RIS","Delay","RxPower","ChannelPower","SNR"]
            j=j+1;
            stat=describe(x.(key));
            if key=="SNR" || key=="RxPower" || key=="ChannelPower"
                stat(end)=min(x.(key));
            end
            pathStats(j,:)=[{names(g),l,char(key)} num2cell(stat)];
        end
    end
end
for key=["TotalSNR","A_SNR","RIS_SNR","FirstD","NoisePower","Identity","NoiseError","NoiseDirection","RISDiff"]
    y=V.(key);
    y=y(isfinite(y));
    if numel(y)==0
        continue
    end
    stat=describe(y);
    if endsWith(key,"SNR")
        stat(end)=min(y);
    end
    k=k+1;
    summary(k,:)=[{'All','Input',0,numel(y),char(key)} num2cell(stat)];
end
head={'Subset','Group','Round','N'};
S=cell2table(summary,'VariableNames',[head {'Metric'} h]);
R=cell2table(rates,'VariableNames',[head {'Correct','High','Low'}]);
W=cell2table(pathStats,'VariableNames',[{'Group','Path','Metric'} h]);
writetable(S,fullfile(folder,'summary.csv'));
writetable(R,fullfile(folder,'rank_rates.csv'));
writetable(W,fullfile(folder,'path_summary.csv'));
writetable(groupsummary(T(T.Round==steps(end),:),{'Group','Rank'}),fullfile(folder,'ranks.csv'));
final=T(T.Round==steps(end),:);
values=reshape(final.NMSE,4,[]).';
paired=[V.Trial V.HighEta V.UnderB values values(:,2)-values(:,4) values(:,4)-values(:,1) values(:,4)-values(:,3)];
writetable(array2table(paired,'VariableNames',{'Trial','HighEta','UnderB','A','B','C','D','BminusD','DminusA','DminusC'}),fullfile(folder,'paired.csv'));
plot_oracle(T,V,steps,folder)
end

function s=describe(x)
% 对误差取最大值，SNR 与信号功率在调用处取最小值。
s=[mean(x) prctile(x,[50 90 95]) max(x)];
end
