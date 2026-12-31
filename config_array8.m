function c = config_array8()
% 继承原场景，收发各八阵元，未归一化方阵 DFT 的导频能量为 T。
c=config();
c.NB=8; c.NU=8; c.T=c.NB;
c.alg.n=[c.NU c.NB c.G c.K];
c.alg.rounds=300;
end
