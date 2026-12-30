function [Y,t] = observe(c)
% 由场景生成 NU×NB×G×K 观测及离线真值 t，直达候选在第 1 列。
v=[c.U c.R]-c.B;
w=[c.B c.R]-c.U;
db=vecnorm(v); du=vecnorm(w);
v=v./db; w=w./du;
phase=2*pi*c.spacing/c.wave;
steer=@(n,x) exp(1i*(0:n-1).'*x);
A=steer(c.NU,phase*w(2,:));
B=steer(c.NB,phase*v(2,:));
C=ones(c.G,c.Rmax);
t.Omega=exp(2i*pi*rand(c.NR,c.G,c.L));
for l=1:c.L
    q=-phase*(v(:,l+1)+w(:,l+1));
    % x 最快，反射矩阵作普通转置。
    C(:,l+1)=t.Omega(:,:,l).'*kron(steer(c.Nz,q(3)),steer(c.Nx,q(1)));
end
amp=@(d) sqrt(c.beta)*d.^(-c.alpha/2).*exp(2i*pi*rand(size(d)));
t.rho=amp(db);
t.rho(2:end)=t.rho(2:end).*amp(du(2:end));
t.tau=[db(1) db(2:end)+du(2:end)]/c.speed;
D=steer(c.K,-2*pi*c.df*t.tau);
% 式 13–22，第四维索引为 k+1，收发外积不共轭。
H=zeros(c.alg.n);
for k=1:c.K
    for g=1:c.G
        H(:,:,g,k)=(A.*(c.active.*t.rho.*C(g,:).*D(k,:)))*B.';
    end
end
j=logical(c.active);
t.F={A(:,j).*t.rho(j),B(:,j),C(:,j),D(:,j)};
t.H=H;
t.X=steer(c.NB,-2*pi*(0:c.T-1)/c.T);
t.variance=sum(abs(H(:)).^2)/(numel(H)*10^(c.snr/10));
W=sqrt(c.T*t.variance)*cnormal(c.NU,c.T,c.G,c.K);
raw=pagemtimes(H,t.X)+W;
Y=pagemtimes(raw,t.X')/c.T;
t.snr=20*log10(norm(H(:))/norm(Y(:)-H(:)));
end
