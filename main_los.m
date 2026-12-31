function folder = main_los()
% 只重跑有直达的 C 组；无直达历史数据仅在离线统计时读取。
timer=tic;
root=fileparts(mfilename('fullpath'));
old=path;
restore=onCleanup(@() path(old));
addpath(fullfile(root,'algorithm'),fullfile(root,'model'),fullfile(root,'utils'),...
    fullfile(root,'experiments'),fullfile(root,'evaluation'));
source=fullfile(root,'results','20261231_140408_957');
load(fullfile(source,'index.mat'),'c');
c.active(1)=1;
c.rank=sum(c.active);
c.alg.prune=true;
thresholds=[0.5 0.6 0.7 0.8 0.85 0.9 0.95 0.99];
folder=fullfile(root,'results',char(datetime('now','Format','yyyyMMdd_HHmmss_SSS')));
mkdir(folder);
disp(folder)
for m=1:c.trials
    r=paired_inputs(c,m);
    r.scale=norm(r.Y(:))/sqrt(numel(r.Y));
    t=tic;
    r.states=vbcp(r.Y/r.scale,c.alg,r.initial);
    seconds(m)=toc(t);
    r.gamma_original=cellfun(@(s) s.gamma_mean/r.scale^2,r.states);
    r.bad=cellfun(@(s) ~(s.f>0 && isfinite(s.f)),r.states);
    save(fullfile(folder,sprintf('trial%03d.mat',m)),'r','c','-v7');
    if mod(m,10)==0
        fprintf('%d %.1f s\n',m,toc(timer))
    end
end
elapsed=toc(timer);
save(fullfile(folder,'index.mat'),'source','c','thresholds','elapsed','seconds')
disp([elapsed sum(seconds)])
end
