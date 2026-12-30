function folder = main_extended()
% 复用百次归一化输入，逐样本保存完整 300 轮状态及前缀核验结果。
root=fileparts(mfilename('fullpath'));
old=path;
restore=onCleanup(@() path(old));
addpath(fullfile(root,'algorithm'),fullfile(root,'utils'),...
    fullfile(root,'evaluation'),fullfile(root,'experiments'));
source='20261230_224522_552';
load(fullfile(root,'results',source,'raw.mat'),'normalized','c');
folder=fullfile(root,'results',char(datetime('now','Format','yyyyMMdd_HHmmss_SSS')));
mkdir(folder);
disp(folder)
j=1:c.alg.rounds;
c.alg.rounds=300;
for m=1:numel(normalized)
    b=normalized(m);
    inputs=rmfield(b,{'states','metrics','gamma_original','bad'});
    r=normalized_pair(inputs,c);
    prefix(m)=isequaln(r.states(:,j),b.states) && isequaln(r.metrics(:,j),b.metrics) ...
        && isequaln(r.gamma_original(:,j),b.gamma_original) && isequaln(r.bad(:,j),b.bad);
    save(fullfile(folder,sprintf('trial%03d.mat',m)),'r','c','source','-v7');
end
save(fullfile(folder,'index.mat'),'prefix','c','source');
disp(find(~prefix))
end
