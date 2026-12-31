function r = paired_inputs(c,m)
% 用试验号固定唯一一份观测、真值和六列初始化。
r.seed=c.seed+m-1;
rng(r.seed,'twister');
[r.Y,r.truth]=observe(c);
a=c.alg;
r.initial=arrayfun(@(n) cnormal(n,c.Rmax),a.n,'UniformOutput',false);
end
