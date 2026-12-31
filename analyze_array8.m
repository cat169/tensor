function analyze_array8(folder)
% 对新旧两种阵列重算末轮子空间和逐路径误差，旧实验不重新推断。
timer=tic;
root=fileparts(mfilename('fullpath'));
old=path;
restore=onCleanup(@() path(old));
addpath(fullfile(root,'evaluation'),fullfile(root,'utils'));
load(fullfile(folder,'index.mat'),'c','elapsed','seconds');
legacy=fullfile(root,'results','20261230_225316_930');
n=c.alg.rounds;
k=0; j=0;
for m=1:c.trials
    file=sprintf('trial%03d.mat',m);
    fresh=load(fullfile(folder,file),'r','z');
    base=load(fullfile(legacy,file),'r','c');
    paired(m)=isequal(base.r.truth.Omega,fresh.r.truth.Omega) && ...
        isequal(base.r.truth.rho,fresh.r.truth.rho);
    for version=1:2
        if version==1
            r=base.r;
            z=array_spaces(r,n);
            nb=base.c.NB;
        else
            r=fresh.r;
            z=fresh.z;
            nb=c.NB;
            v(:,:,m)=reshape([r.metrics.v],3,n);
            angles(:,:,:,m)=z.angle;
            errors(:,:,:,m)=permute(reshape([r.metrics.err],4,3,n),[2 3 1]);
            rankC(m,:)=[r.metrics(3,:).Rhat];
            ratios(:,:,m)=cellfun(@(s) max(s.lambda_mean)/min(s.lambda_mean),r.states);
        end
        deletion=find(cellfun(@(s) numel(s.deleted)>0,r.states(3,:)));
        first=NaN;
        if any(deletion)
            first=deletion(1);
        end
        for g=1:3
            k=k+1;
            s=r.states{g,n};
            q=r.metrics(g,n);
            [~,e]=score(s,r.truth);
            zero=any(cellfun(@(u) ~any([u.MA;u.MB;u.MC;u.MD],'all'),r.states(g,:)));
            rows(k,:)=[nb m g r.seed r.metrics(3,n).Rhat first q.v q.db s.P ...
                max(s.lambda_mean)/min(s.lambda_mean) zero r.same any(r.bad(g,:)) r.truth.snr ...
                reshape(z.angle(g,end,:),1,4) q.err z.trueDim reshape(z.dim(g,end,:),1,4) ...
                reshape(z.distance(g,end,:),1,4)];
            j=j+c.rank;
            paths(j-c.rank+1:j,:)=[repmat([nb m g],c.rank,1) (1:c.rank)' e];
        end
    end
end
suffix=["UE","BS","RIS","Delay"];
D=array2table(rows,'VariableNames',["Array","Trial","Group","Seed","RankC","FirstC","Linear","NMSE","Rank","Ratio","Zero","Same","Bad","SNR",...
    "LPA"+suffix,"Error"+suffix,"True"+suffix,"Dim"+suffix,"Distance"+suffix]);
P=array2table(paths,'VariableNames',["Array","Trial","Group","Path",suffix]);
writetable(D,fullfile(folder,'trials.csv'));
writetable(P,fullfile(folder,'paths.csv'));
array_statistics(D,P,c,folder);
% 先沿试验维求均值，分开保存 C 组秩频率及每轮共享精度比。
curves=[(1:n)' 10*log10(mean(v,3)).' mean(rankC==c.rank,1).' ...
    mean(rankC>c.rank,1).' mean(rankC<c.rank,1).' mean(ratios,3).'];
names=["Round","A","B","C","Correct","High","Low","RatioA","RatioB","RatioC"];
for f=1:4
    curves=[curves mean(angles(:,:,f,:),4,'omitnan').' mean(errors(:,:,f,:),4).'];
    names=[names "LPA"+suffix(f)+["A","B","C"] "Error"+suffix(f)+["A","B","C"]];
end
writetable(array2table(curves,'VariableNames',names),fullfile(folder,'convergence.csv'));
plot_array8(curves,folder);
timing=array2table([elapsed sum(seconds) toc(timer) sum(paired)],...
    'VariableNames',{'TotalExperiment','PairedEstimationAndScoring','Analysis','SharedChannelDraws'});
writetable(timing,fullfile(folder,'timing.csv'));
disp(timing)
end
