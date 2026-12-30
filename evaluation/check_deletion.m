function event = check_deletion(r,i,a)
% 离线回放第 i 轮剪枝前状态，按共同匹配判断删除列是否对应真实路径。
s=r.states{2,i-1};
Y=r.Y/r.scale;
[s.MA,s.SigmaA,s.GA]=update_factor_A(unfold(Y,1),s);
[s.MB,s.SigmaB,s.GB]=update_factor_B(unfold(Y,2),s);
[s.MC,s.SigmaC,s.GC]=update_factor_C(unfold(Y,3),s);
[s.MD,s.SigmaD,s.GD]=update_factor_D(unfold(Y,4),s);
s=update_lambda(s,a);
s=update_gamma(unfold(Y,1),s);
after=r.states{2,i};
exact=isequaln(prune_components(s,a),after);
rows=diagnose_columns(s,r.truth,r.scale);
for j=1:numel(after.deleted)
    id=after.deleted(j);
    l=find(s.ids(rows(:,2))==id);
    event(j,:)=[i id l l<=size(r.truth.F{1},2) rows(l,8) rows(l,6) exact];
end
end
