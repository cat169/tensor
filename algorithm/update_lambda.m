function s = update_lambda(s,a)
% 式 249–253，由四个最新二阶矩更新 P 个共享精度。
s.energy=real(diag(s.GA+s.GB+s.GC+s.GD));
s.d=a.d0+s.energy;
s.lambda_mean=(a.c0+sum(a.n))./s.d;
s.Lambda=diag(s.lambda_mean);
end
