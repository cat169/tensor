function diagnose_extended(folder)
% 从逐样本 MAT 提取检查点，不向算法回传任何真值。
root=fileparts(mfilename('fullpath'));
old=path;
restore=onCleanup(@() path(old));
addpath(fullfile(root,'evaluation'),fullfile(root,'utils'));
load(fullfile(folder,'index.mat'),'prefix','c');
steps=[10 30 50 100 150 200 250 300];
samples=zeros(numel(prefix)*numel(steps)*3,14);
cols=zeros(numel(prefix)*numel(steps)*6,15);
k=0; u=0;
for m=1:numel(prefix)
    load(fullfile(folder,sprintf('trial%03d.mat',m)),'r');
    for i=steps
        for g=1:3
            s=r.states{g,i}; q=r.metrics(g,i);
            k=k+1;
            samples(k,:)=[m g i q.v q.db q.err max(s.lambda_mean)/min(s.lambda_mean) ...
                s.P prefix(m) r.same any(r.bad(g,:))];
            if g==2
                [rows,e]=diagnose_columns(s,r.truth,r.scale);
                match(m,i)=isequaln(e,q.err);
                cols(u+(1:6),:)=[repmat([m i],6,1) rows];
                u=u+6;
            end
        end
    end
end
disp(sum(~match(:,steps),'all'))
D=array2table(samples,'VariableNames',{'Trial','Group','Round','Linear','NMSE','UE','BS','RIS','Delay','Ratio','Rank','Prefix','Paired','BadRate'});
B=array2table(cols,'VariableNames',{'Trial','Round','Path','Column','MaxLambda','Lambda','Energy','TensorEnergy','Nearest','Similarity','PairCos','Before','After','Projection','MatchedProjection'});
writetable(D,fullfile(folder,'samples.csv'));
writetable(B,fullfile(folder,'columns.csv'));
k=0;
for i=steps
    for g=1:3
        d=D(D.Round==i & D.Group==g,:);
        k=k+1;
        S(k,:)=[g i 10*log10(mean(d.Linear)) 10*log10(median(d.Linear)) max(d.NMSE) ...
            mean(d{:,6:9},1) prctile(d.Ratio,[50 90 95 100]) ...
            mean(d.Rank==c.rank) mean(d.Rank<c.rank) mean(d.Rank>c.rank)];
    end
end
T=array2table(S,'VariableNames',{'Group','Round','MeanDB','MedianDB','WorstDB','UE','BS','RIS','Delay','MedianRatio','P90','P95','MaxRatio','Correct','Low','High'});
writetable(T,fullfile(folder,'summary.csv'));
A=sortrows(D(D.Group==1 & D.Round==steps(end),:),'NMSE','descend');
writetable(A(1:10,:),fullfile(folder,'worstA.csv'));
end
