function folder = main_oracle()
% C 固定五列，D 六列起剪枝。两组共享物理残差与原始复高斯初值。
timer=tic;
root=fileparts(mfilename('fullpath'));
old=path;
restore=onCleanup(@() path(old));
addpath(fullfile(root,'experiments'),fullfile(root,'utils'),fullfile(root,'algorithm'));
source=fullfile(root,'results','20261231_142555_241');
load(fullfile(source,'index.mat'),'c');
folder=fullfile(root,'results',char(datetime('now','Format','yyyyMMdd_HHmmss_SSS')));
mkdir(folder);
disp(folder)
for m=1:c.trials
    file=sprintf('trial%03d.mat',m);
    load(fullfile(source,file),'r');
    o=oracle_input(r);
    Y=o.Y/o.scale;
    a=c.alg;
    for g=1:2
        a.prune=g==2;
        init=o.initial;
        if g==1
            init=cellfun(@(x) x(:,1:c.L),init,'UniformOutput',false);
        end
        t=tic;
        o.states(g,:)=vbcp(Y,a,init);
        seconds(m,g)=toc(t);
    end
    o.gamma_original=cellfun(@(s) s.gamma_mean/o.scale^2,o.states);
    o.bad=cellfun(@(s) ~(isfinite(s.f) && s.f>0),o.states);
    save(fullfile(folder,file),'o','c','-v7');
    if mod(m,10)==0
        fprintf('%d %.1fs\n',m,toc(timer))
    end
end
elapsed=toc(timer);
save(fullfile(folder,'index.mat'),'source','c','seconds','elapsed')
disp([elapsed sum(seconds,1)])
end
