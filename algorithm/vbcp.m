function history = vbcp(Y,a,F)
% 四阶观测、算法参数和独立初值输入，每轮保存更新后的状态。
U=cell(1,4);
for n=1:4
    U{n}=unfold(Y,n);
end
s=initialize_vbcp(a,F);
history=cell(1,a.rounds);
for i=1:a.rounds
    % 顺序刷新，左侧因子用本轮值，右侧用上轮值。
    [s.MA,s.SigmaA,s.GA]=update_factor_A(U{1},s);
    [s.MB,s.SigmaB,s.GB]=update_factor_B(U{2},s);
    [s.MC,s.SigmaC,s.GC]=update_factor_C(U{3},s);
    [s.MD,s.SigmaD,s.GD]=update_factor_D(U{4},s);
    s=update_lambda(s,a);
    s=update_gamma(U{1},s);
    s.deleted=zeros(1,0);
    if a.prune && i>=a.start
        s=prune_components(s,a);
    end
    history{i}=s;
end
end
