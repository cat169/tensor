function s = initialize_vbcp(a,F)
% 四组 n×P 初值共用列编号，初始后验速率独立于先验。
s.P=size(F{1},2);
s.ids=1:s.P;
s.count=zeros(s.P,1);
s.d=a.initialD*ones(s.P,1);
s.f=a.initialF;
s.lambda_mean=(a.c0+sum(a.n))./s.d;
s.Lambda=diag(s.lambda_mean);
s.gamma_mean=prod(a.n)/s.f;
for i=1:4
    x=char(64+i);
    s.(['M' x])=F{i};
    s.(['Sigma' x])=eye(s.P);
    s.(['G' x])=F{i}'*F{i}+a.n(i)*eye(s.P);
end
end
