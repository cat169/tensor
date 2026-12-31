function errors = verify_config(c)
% 从独立外积及离散复扰动计算参考值，返回各项相对误差。
rng(c.seed);
[~,t]=observe(c);
errors.dft=norm(t.X*t.X'/c.T-eye(c.NB),'fro');
rel=@(x,y) norm(x(:)-y(:))/norm(y(:));
errors.pilot=rel(pagemtimes(pagemtimes(t.H,t.X),t.X')/c.T,t.H);
X=zeros(c.alg.n);
for r=1:c.rank
    X=X+t.F{1}(:,r).*t.F{2}(:,r).'.*reshape(t.F{3}(:,r),1,1,[]).*reshape(t.F{4}(:,r),1,1,1,[]);
end
errors.cp=rel(X,t.H);
for n=1:4
    j=setdiff(4:-1:1,n,'stable');
    errors.mode(n)=rel(t.F{n}*kr(t.F{j}).',unfold(X,n));
end
a=c.alg; a.n=[2 3 2 3];
Y=cnormal(2,3,2,3);
F=arrayfun(@(n) cnormal(n,2),a.n,'UniformOutput',false);
s=initialize_vbcp(a,F);
s.gamma_mean=2; s.Lambda=diag([1 2]);
% 正负两对复列扰动精确复现每行协方差，四维独立枚举。
for n=1:4
    x=char(64+n);
    fun=str2func(['update_factor_' x]);
    U=unfold(Y,n);
    [M,V,G]=fun(U,s);
    L=chol((V+V')/2,'lower');
    delta=sqrt(2)*[L -L];
    gram=zeros(2);
    for j=1:4
        Q{n,j}=M+delta(:,j).';
        gram=gram+Q{n,j}'*Q{n,j}/4;
    end
    errors.gram(n)=rel(G,gram);
    s.(['M' x])=M;
    s.(['G' x])=G;
end
s=update_gamma(unfold(Y,1),s);
ref=0;
for i=1:256
    [b,d,e,f]=ind2sub([4 4 4 4],i);
    R=unfold(Y,1)-Q{1,b}*kr(Q{4,f},Q{3,e},Q{2,d}).';
    ref=ref+norm(R,'fro')^2/256;
end
errors.rate=rel(s.f,ref);
errors.gamma=rel(s.gamma_mean,numel(Y)/ref);
disp(errors)
end
