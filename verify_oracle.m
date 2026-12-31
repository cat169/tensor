function verify_oracle()
% 样本一单独核验直达、RIS、噪声以及 RMS 标度。
root=fileparts(mfilename('fullpath'));
old=path;
restore=onCleanup(@() path(old));
addpath(fullfile(root,'experiments'),fullfile(root,'utils'));
load(fullfile(root,'results','20261231_142555_241','trial001.mat'),'r');
o=oracle_input(r);
F=r.truth.F;
L=F{1}(:,1).*F{2}(:,1).'.*reshape(F{3}(:,1),1,1,[]).*reshape(F{4}(:,1),1,1,1,[]);
disp([norm(L(:)-o.los(:))/norm(L(:)) o.residual o.noiseError ...
    abs(norm(o.Y(:)/o.scale)/sqrt(numel(o.Y))-1)])
disp([r.truth.snr o.snr o.pathSNR])
end
