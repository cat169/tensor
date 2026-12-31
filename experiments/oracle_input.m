function o = oracle_input(r)
% 从导频恢复后的物理观测减直达项。独立外积生成 RIS 评分真值。
F=r.truth.F;
shape=size(r.Y);
o.los=reshape(F{1}(:,1)*kr(F{4}(:,1),F{3}(:,1),F{2}(:,1)).',shape);
o.Y=r.Y-o.los;
o.scale=norm(o.Y(:))/sqrt(numel(o.Y));
o.initial=r.initial;
o.seed=r.seed;
% 以下仅离线核验和评分，原始噪声取自历史观测残差。
o.noise=r.Y-r.truth.H;
o.truth.F=cellfun(@(x) x(:,2:end),F,'UniformOutput',false);
H=zeros(shape);
for l=2:size(F{1},2)
    X=F{1}(:,l).*F{2}(:,l).'.*reshape(F{3}(:,l),1,1,[]).*reshape(F{4}(:,l),1,1,1,[]);
    H=H+X;
    o.power(l-1)=mean(abs(X(:)).^2);
end
o.truth.H=H;
o.noisePower=mean(abs(o.noise(:)).^2);
o.pathSNR=10*log10(o.power/o.noisePower);
o.snr=10*log10(mean(abs(H(:)).^2)/o.noisePower);
o.residual=norm(o.Y(:)-(H(:)+o.noise(:)))/norm(o.Y(:));
o.noiseError=norm((o.Y(:)-H(:))-o.noise(:))/norm(o.noise(:));
end
