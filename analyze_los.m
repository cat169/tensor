function analyze_los(folder)
% 对两场景 C 组末轮离线评分，路径 0 为直达，1 至 5 为反射，-1 为未匹配。
timer=tic;
root=fileparts(mfilename('fullpath'));
old=path;
restore=onCleanup(@() path(old));
addpath(fullfile(root,'evaluation'),fullfile(root,'utils'));
load(fullfile(folder,'index.mat'),'source','c','thresholds','elapsed','seconds');
k=0; j=0; u=0;
for m=1:c.trials
    file=sprintf('trial%03d.mat',m);
    prior=load(fullfile(source,file),'r','c');
    fresh=load(fullfile(folder,file),'r');
    paired=isequaln(prior.r.initial,fresh.r.initial) && ...
        isequaln(prior.r.truth.Omega,fresh.r.truth.Omega) && ...
        isequaln(prior.r.truth.rho,fresh.r.truth.rho);
    for present=0:1
        if present
            r=fresh.r;
            active=c.active;
        else
            r=prior.r;
            active=prior.c.active;
        end
        s=r.states{end,end};
        [eta,peak,candidate]=los_eta(s.MC);
        % 以上候选已固定，真值只用于统一匹配、打标签和计分。
        t=r.truth;
        [q,e,col]=score(s,t);
        X=r.scale*(s.MA*kr(s.MD,s.MC,s.MB).');
        v=norm(t.H(:)-X(:))^2/norm(t.H(:))^2;
        paths=find(active)-1;
        label=-ones(1,numel(col));
        label(col(1:numel(paths)))=paths;
        trueEta=NaN; hit=false; bestID=NaN;
        if present && col(1)<=s.P
            trueEta=eta(col(1));
            hit=candidate==col(1);
        end
        if candidate>0
            bestID=s.ids(candidate);
        end
        for a=1:s.P
            j=j+1;
            columns(j,:)=[present m s.ids(a) label(a) eta(a) a==candidate];
        end
        for a=1:numel(paths)
            % 单路径原始无噪导频接收功率，平均到每一接收阵元和每一资源位置。
            H=reshape(t.F{1}(:,a)*kr(t.F{4}(:,a),t.F{3}(:,a),t.F{2}(:,a)).',size(t.H));
            raw=pagemtimes(H,t.X);
            u=u+1;
            pathData(u,:)=[present m paths(a) mean(abs(H(:)).^2) mean(abs(raw(:)).^2) e(a,:)];
        end
        k=k+1;
        trials(k,:)=[present m r.seed peak bestID trueEta hit q.Rhat numel(paths) ...
            v 10*log10(v) q.err t.snr paired any(r.bad(end,:))];
    end
end
T=array2table(trials,'VariableNames',{'Present','Trial','Seed','Peak','CandidateID','TrueEta','Hit','Rank','Truth','Linear','NMSE','UE','BS','RIS','Delay','SNR','Paired','BadRate'});
D=array2table(columns,'VariableNames',{'Present','Trial','OriginalID','Path','Eta','Candidate'});
P=array2table(pathData,'VariableNames',{'Present','Trial','Path','ChannelPower','RxPower','UE','BS','RIS','Delay'});
writetable(T,fullfile(folder,'trials.csv'));
writetable(D,fullfile(folder,'columns.csv'));
writetable(P,fullfile(folder,'paths.csv'));
los_statistics(T,D,P,thresholds,folder);
writetable(array2table([elapsed sum(seconds) toc(timer)],'VariableNames',...
    {'Experiment','VB','Analysis'}),fullfile(folder,'timing.csv'));
end
