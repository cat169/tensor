function [MD,SigmaD,GD] = update_factor_D(U,s)
% 式 213–216，由时延展开及最新状态计算 n×P 均值和两个 P×P 矩阵。
Z=kr(s.MC,s.MB,s.MA);
H=s.GC.*s.GB.*s.GA;
precision=s.gamma_mean*H+s.Lambda;
SigmaD=precision\eye(s.P);
% 行变量普通转置为列，设计矩阵只取共轭。
MD=s.gamma_mean*U*conj(Z)*SigmaD.';
GD=MD'*MD+size(U,1)*SigmaD.';
end
