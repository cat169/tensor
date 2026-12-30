function [MA,SigmaA,GA] = update_factor_A(U,s)
% 式 120–123，由用户展开及最新状态计算 n×P 均值和两个 P×P 矩阵。
Z=kr(s.MD,s.MC,s.MB);
H=s.GD.*s.GC.*s.GB;
precision=s.gamma_mean*H+s.Lambda;
SigmaA=precision\eye(s.P);
% 行变量普通转置为列，设计矩阵只取共轭。
MA=s.gamma_mean*U*conj(Z)*SigmaA.';
GA=MA'*MA+size(U,1)*SigmaA.';
end
