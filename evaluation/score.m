function [q,pathError,col] = score(s,t)
% 用真值离线计算线性 NMSE、保留秩及同一排列下四维平均误差。
M={s.MA,s.MB,s.MC,s.MD};
X=s.MA*kr(s.MD,s.MC,s.MB).';
q.v=norm(t.H(:)-X(:))^2/norm(t.H(:))^2;
q.db=10*log10(q.v);
q.Rhat=s.P;
L=size(t.F{1},2);
q.extra=max(0,s.P-L);
n=max(L,s.P);
xi=zeros(n,n,4);
for i=1:4
    d=vecnorm(t.F{i}).'*vecnorm(M{i});
    z=abs(t.F{i}'*M{i});
    z(d~=0)=z(d~=0)./d(d~=0);
    xi(1:L,1:s.P,i)=z;
end
col=hungarian(prod(xi,3));
idx=sub2ind([n n],(1:L)',col(1:L));
pathError=1-xi(idx+(0:3)*n^2).^2;
q.err=mean(pathError,1);
end
