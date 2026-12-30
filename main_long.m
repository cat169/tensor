function folder = main_long()
% 从 300 轮原始输入重新估计，结果两行依次对应 B、C。
start=tic;
root=fileparts(mfilename('fullpath'));
old=path;
restore=onCleanup(@() path(old));
addpath(fullfile(root,'algorithm'),fullfile(root,'utils'),fullfile(root,'evaluation'));
source=fullfile(root,'results','20261230_225316_930');
load(fullfile(source,'index.mat'),'c');
prefix=1:c.alg.rounds;
c.alg.rounds=2000;
folder=fullfile(root,'results',char(datetime('now','Format','yyyyMMdd_HHmmss_SSS')));
mkdir(folder);
disp(folder)
for m=1:c.trials
    file=sprintf('trial%03d.mat',m);
    data=load(fullfile(source,file),'r');
    b=data.r;
    r=rmfield(b,{'states','metrics','gamma_original','bad','same'});
    Y=r.Y/r.scale;
    for g=1:2
        a=c.alg;
        a.prune=g==2;
        timer=tic;
        h=vbcp(Y,a,r.initial);
        seconds(m,g)=toc(timer);
        for i=1:a.rounds
            s=h{i};
            q=score(s,r.truth);
            X=r.scale*(s.MA*kr(s.MD,s.MC,s.MB).');
            q.v=norm(r.truth.H(:)-X(:))^2/norm(r.truth.H(:))^2;
            q.db=10*log10(q.v);
            r.metrics(g,i)=q;
            r.gamma_original(g,i)=s.gamma_mean/r.scale^2;
            r.bad(g,i)=~(s.f>0 && isfinite(s.f));
        end
        r.states(g,:)=h;
        same(m,g)=isequaln(h(prefix),b.states(g+1,:)) && ...
            isequaln(r.metrics(g,prefix),b.metrics(g+1,:)) && ...
            isequaln(r.gamma_original(g,prefix),b.gamma_original(g+1,:)) && ...
            isequaln(r.bad(g,prefix),b.bad(g+1,:));
    end
    save(fullfile(folder,file),'r','c','-v7');
    if mod(m,10)==0
        fprintf('%d: %.1f s, mismatch %d\n',m,toc(start),nnz(~same));
    end
end
elapsed=toc(start);
save(fullfile(folder,'index.mat'),'c','same','seconds','elapsed','source');
disp([elapsed sum(seconds,1)])
end
