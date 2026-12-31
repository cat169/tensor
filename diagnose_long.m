function diagnose_long(folder)
% 从本地完整轨迹提取每百轮指标、逐次删除和第 300 轮未剪枝子集。
timer=tic;
root=fileparts(mfilename('fullpath'));
old=path;
restore=onCleanup(@() path(old));
addpath(fullfile(root,'algorithm'),fullfile(root,'utils'),fullfile(root,'evaluation'));
load(fullfile(folder,'index.mat'),'c','same','seconds','elapsed');
steps=100:100:c.alg.rounds;
samples=zeros(c.trials*2*numel(steps),27);
paths=zeros(size(samples,1)*c.rank,8);
events=zeros(0,8);
k=0;
for m=1:c.trials
    load(fullfile(folder,sprintf('trial%03d.mat',m)),'r');
    z=array_spaces(r,steps);
    rounds=find(cellfun(@(s) numel(s.deleted)>0,r.states(2,:)));
    first=[NaN NaN NaN];
    for i=rounds
        e=check_deletion(r,i,c.alg);
        events=[events;repmat(m,size(e,1),1) e];
        if i==rounds(1)
            first=e(1,[1 2 4]);
        end
    end
    late=r.states{2,300}.P==c.Rmax;
    trial(m,:)=[m late first numel(rounds) r.states{2,end}.P same(m,:) seconds(m,:) any(r.bad(:))];
    for t=1:numel(steps)
        i=steps(t);
        b=r.states{1,i};
        rows=diagnose_columns(b,r.truth,r.scale);
        extra=rows(end,:);
        for g=1:2
            s=r.states{g,i};
            q=r.metrics(g,i);
            k=k+1;
            [~,err]=score(s,r.truth);
            paths((k-1)*c.rank+(1:c.rank),:)=[repmat([m g i],c.rank,1) (1:c.rank)' err];
            samples(k,:)=[m g i q.v q.db q.err s.P max(s.lambda_mean)/min(s.lambda_mean) ...
                late extra(2) extra(3) extra(6) ...
                reshape(z.angle(g,t,:),1,4) reshape(z.dim(g,t,:),1,4) ...
                reshape(z.distance(g,t,:),1,4)];
        end
    end
end
D=array2table(samples,'VariableNames',{'Trial','Group','Round','Linear','NMSE','UE','BS','RIS','Delay','Rank','Ratio','Late','BExtra','BAgree','BTensorEnergy', ...
    'LPAUE','LPABS','LPARIS','LPADelay','DimUE','DimBS','DimRIS','DimDelay', ...
    'DistanceUE','DistanceBS','DistanceRIS','DistanceDelay'});
T=array2table(trial,'VariableNames',{'Trial','Late','First','Column','Wrong','Events','FinalRank','PrefixB','PrefixC','SecondsB','SecondsC','BadRate'});
E=array2table(events,'VariableNames',{'Trial','Round','Column','Path','Wrong','Similarity','TensorEnergy','Replay'});
P=array2table(paths,'VariableNames',{'Trial','Group','Round','Path','UE','BS','RIS','Delay'});
writetable(P,fullfile(folder,'paths.csv'));
writetable(D,fullfile(folder,'samples.csv'));
writetable(T,fullfile(folder,'trials.csv'));
writetable(E,fullfile(folder,'events.csv'));
writetable(D(D.Late==1 & D.Round>=300,:),fullfile(folder,'late.csv'));
k=0;
for g=1:2
    for i=steps
        d=D(D.Round==i & D.Group==g,:);
        k=k+1;
        lateRows=d(d.Late==1,:);
        cohort(k,:)=[g i height(lateRows) 10*log10(mean(lateRows.Linear)) ...
            sum(lateRows.Rank==c.rank) sum(lateRows.Rank>c.rank) sum(lateRows.Rank<c.rank) ...
            median(lateRows.Ratio)];
        summary(k,:)=[g i 10*log10(mean(d.Linear)) mean(d{:,6:9},1) ...
            prctile(d.Ratio,[50 90 95]) mean(d.BAgree) ...
            mean(d.Rank==c.rank) mean(d.Rank>c.rank) mean(d.Rank<c.rank) ...
            mean(d{:,16:19},1,'omitnan') mean(d.Ratio)];
    end
end
S=array2table(summary,'VariableNames',{'Group','Round','NMSE','UE','BS','RIS','Delay','Median','P90','P95','BAgree','Correct','High','Low', ...
    'LPAUE','LPABS','LPARIS','LPADelay','MeanRatio'});
L=array2table(cohort,'VariableNames',{'Group','Round','N','NMSE','CorrectCount','HighCount','LowCount','MedianRatio'});
writetable(L,fullfile(folder,'cohort.csv'));
writetable(S,fullfile(folder,'summary.csv'));
disp([nnz(~same) nnz(~E.Replay) sum(E.Wrong) sum(T.BadRate)])
plot_long(S,folder);
plot_long_factors(S,folder);
time=array2table([elapsed sum(seconds,1) toc(timer)],'VariableNames',{'Experiment','VB_B','VB_C','Diagnostics'});
writetable(time,fullfile(folder,'timing.csv'));
end
