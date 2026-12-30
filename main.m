function folder = main(N)
% 在独立目录保存 N 次配对观测、算法轨迹和离线评分。
root=fileparts(mfilename('fullpath'));
old=path;
restore=onCleanup(@() path(old));
for name={'algorithm','model','utils','evaluation','experiments'}
    addpath(fullfile(root,name{1}));
end
c=config();
folder=fullfile(root,'results',char(datetime('now','Format','yyyyMMdd_HHmmss_SSS')));
mkdir(folder);
disp(folder)
for m=1:N
    runs(m)=paired(c,m);
end
save(fullfile(folder,'raw.mat'),'c','runs','-v7.3');
summarize(runs,c,folder);
end
