function c = config()
% 固定场景，坐标按列存放，单位为米。
c.NB=5; c.NU=5; c.Nx=5; c.Nz=5; c.NR=c.Nx*c.Nz;
c.L=5; c.Rmax=6; c.rank=5; c.active=[0 1 1 1 1 1];
c.wave=0.0107; c.spacing=c.wave/2; c.speed=3e8;
c.bandwidth=40e6; c.K=30; c.df=c.bandwidth/c.K;
c.G=8; c.T=5; c.beta=10^(-15/10); c.alpha=2.5;
c.B=[50;-2;10]; c.U=[-50;-6;1.5];
c.R=[-23 23 33 49 -40;5 13 19 19 10;5 6 4 7 5];
c.snr=30; c.seed=20261230; c.trials=100;
a.n=[c.NU c.NB c.G c.K]; a.rounds=50;
a.c0=1e-6; a.d0=1e-6; a.initialD=1e-6; a.initialF=1e-6;
a.start=5; a.threshold=1000; a.duration=3;
c.alg=a;
end
