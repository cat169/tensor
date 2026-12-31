function array_statistics(D,P,c,folder)
% 按同一试验 C 的末轮列数分层，三组共享样本集合。空层仅报样本数。
labels={'All','Correct','High','Low'};
k=0; j=0; u=0;
for nb=unique(D.Array).'
    d=D(D.Array==nb,:);
    masks=[true(height(d),1) d.RankC==c.rank d.RankC>c.rank d.RankC<c.rank];
    for a=1:4
        count=sum(masks(:,a))/3;
        j=j+1;
        counts(j,:)={nb,labels{a},count,count/c.trials};
        if count==0
            continue
        end
        for g=1:3
            x=d(masks(:,a) & d.Group==g,:);
            for name=["NMSE","Rank","Ratio","Zero","SNR",string(x.Properties.VariableNames(15:end))]
                k=k+1;
                if name=="NMSE"
                    values=10*log10(stats(x.Linear));
                else
                    values=stats(x.(name));
                end
                summary(k,:)=[{nb,labels{a},g,char(name),count} num2cell(values)];
            end
            if g==3 && any(isfinite(x.FirstC))
                k=k+1;
                y=x.FirstC(isfinite(x.FirstC));
                summary(k,:)=[{nb,labels{a},g,'FirstC',numel(y)} num2cell(stats(y))];
            end
        end
    end
    for g=1:3
        for l=1:c.rank
            x=P(P.Array==nb & P.Group==g & P.Path==l,:);
            for f=5:8
                u=u+1;
                byPath(u,:)=[{nb,g,l,x.Properties.VariableNames{f}} num2cell(stats(x{:,f}))];
            end
        end
    end
end
h={'Mean','Median','P90','P95','Maximum'};
S=cell2table(summary,'VariableNames',[{'Array','Class','Group','Metric','N'} h]);
R=cell2table(counts,'VariableNames',{'Array','Class','N','Rate'});
F=cell2table(byPath,'VariableNames',[{'Array','Group','Path','Factor'} h]);
writetable(S,fullfile(folder,'summary.csv'));
writetable(R,fullfile(folder,'classes.csv'));
writetable(F,fullfile(folder,'path_summary.csv'));
writetable(groupsummary(D(D.Group==3,:),{'Array','RankC'}),fullfile(folder,'ranks.csv'));
end

function v=stats(x)
% 仅零维空间的未定义主角度无数值，原始行始终保留。
v=[mean(x,'omitnan') prctile(x,[50 90 95]) max(x)];
end
