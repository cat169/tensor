function folder = main_normalized(stage)
% 阶段 1 单次，阶段 2 百次。直接复用原始四阶观测和四组初始矩阵。
root=fileparts(mfilename('fullpath'));
old=path;
restore=onCleanup(@() path(old));
addpath(fullfile(root,'algorithm'),fullfile(root,'utils'),...
    fullfile(root,'evaluation'),fullfile(root,'experiments'));
cfg=normalization_config();
source=cfg.sources{stage};
load(fullfile(root,'results',source,'raw.mat'),'c','runs');
folder=fullfile(root,'results',char(datetime('now','Format','yyyyMMdd_HHmmss_SSS')));
mkdir(folder);
disp(folder)
for m=1:numel(runs)
    normalized(m)=normalized_pair(runs(m),c);
end
save(fullfile(folder,'raw.mat'),'cfg','source','c','normalized','-v7.3');
compare_normalized(runs,normalized,c,folder);
end
