function [rows,err] = diagnose_columns(s,t,scale)
% 离线复现 score 的共同排列。按真实路径顺序输出，补零行对应冗余列。
M={s.MA,s.MB,s.MC,s.MD};
L=size(t.F{1},2);
n=max(L,s.P);
xi=zeros(n,n,4);
for i=1:4
    d=vecnorm(t.F{i}).'*vecnorm(M{i});
    z=abs(t.F{i}'*M{i});
    z(d~=0)=z(d~=0)./d(d~=0);
    xi(1:L,1:s.P,i)=z;
end
W=prod(xi,3);
col=hungarian(W);
idx=sub2ind([n n],(1:L)',col(1:L));
err=mean(1-xi(idx+(0:3)*n^2).^2,1);
% 列向量为原尺度秩一张量的向量化，保留复相位以检查叠加效果。
X=scale*kr(s.MD,s.MC,kr(s.MB,s.MA,ones(1,s.P)));
T=kr(t.F{4},t.F{3},kr(t.F{2},t.F{1},ones(1,L)));
[~,peak]=max(s.lambda_mean);
rows=zeros(s.P,13);
for l=1:s.P
    j=col(l);
    [best,p]=max(W(1:L,j));
    h=col(p);
    a=T(:,p); b=X(:,h); x=X(:,j);
    % 与最近真值已匹配列的相关性及叠加前后相对平方残差。
    corr=0;
    if norm(b)*norm(x)>0
        corr=abs(b'*x)/(norm(b)*norm(x));
    end
    rows(l,:)=[l j j==peak s.lambda_mean(j) s.energy(j) norm(x)^2 ...
        p best corr norm(a-b)^2/norm(a)^2 norm(a-b-x)^2/norm(a)^2 ...
        real(a'*x)/norm(a)^2 real(a'*b)/norm(a)^2];
end
end
