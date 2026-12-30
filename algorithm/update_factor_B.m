function [MB,SigmaB,GB] = update_factor_B(U,s)
% 式 151–154，由基站展开及最新状态计算 n×P 均值和两个 P×P 矩阵。
Z=kr(s.MD,s.MC,s.MA);
H=s.GD.*s.GC.*s.GA;
precision=s.gamma_mean*H+s.Lambda;
SigmaB=precision\eye(s.P);
% 行变量普通转置为列，设计矩阵只取共轭。
MB=s.gamma_mean*U*conj(Z)*SigmaB.';
GB=MB'*MB+size(U,1)*SigmaB.';
end
