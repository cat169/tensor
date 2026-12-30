function [MC,SigmaC,GC] = update_factor_C(U,s)
% 式 182–185，由配置展开及最新状态计算 n×P 均值和两个 P×P 矩阵。
Z=kr(s.MD,s.MB,s.MA);
H=s.GD.*s.GB.*s.GA;
precision=s.gamma_mean*H+s.Lambda;
SigmaC=precision\eye(s.P);
% 行变量普通转置为列，设计矩阵只取共轭。
MC=s.gamma_mean*U*conj(Z)*SigmaC.';
GC=MC'*MC+size(U,1)*SigmaC.';
end
