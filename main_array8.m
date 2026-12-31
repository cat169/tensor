function folder = main_array8()
% 八阵元配对实验，全部估计结束后逐样本离线计算子空间指标。
timer=tic;
root=fileparts(mfilename('fullpath'));
old=path;
restore=onCleanup(@() path(old));
addpath(fullfile(root,'algorithm'),fullfile(root,'model'),fullfile(root,'utils'),...
    fullfile(root,'experiments'),fullfile(root,'evaluation'));
c=config_array8();
folder=fullfile(root,'results',char(datetime('now','Format','yyyyMMdd_HHmmss_SSS')));
mkdir(folder);
disp(folder)
for m=1:c.trials
    t=tic;
    r=normalized_pair(paired_inputs(c,m),c);
    seconds(m)=toc(t);
    z=array_spaces(r,1:c.alg.rounds);
    same(m)=r.same;
    bad(m)=any(r.bad(:));
    save(fullfile(folder,sprintf('trial%03d.mat',m)),'c','r','z','-v7');
    if mod(m,10)==0
        fprintf('%d %.2fs mismatch=%d bad=%d\n',m,toc(timer),nnz(~same),nnz(bad));
    end
end
elapsed=toc(timer);
save(fullfile(folder,'index.mat'),'c','same','bad','seconds','elapsed');
disp([elapsed sum(seconds)])
end
