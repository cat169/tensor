function s = prune_components(s,a)
% 式 290–291，连续超限后同步删除，记录原始编号。
high=s.lambda_mean/min(s.lambda_mean)>a.threshold;
s.count=(s.count+1).*high;
keep=s.count<a.duration;
s.deleted=s.ids(~keep);
s.ids=s.ids(keep);
s.P=sum(keep);
for x='ABCD'
    m=['M' x]; g=['G' x]; v=['Sigma' x];
    s.(m)=s.(m)(:,keep);
    s.(g)=s.(g)(keep,keep);
    s.(v)=s.(v)(keep,keep);
end
s.lambda_mean=s.lambda_mean(keep);
s.Lambda=diag(s.lambda_mean);
s.energy=s.energy(keep);
s.d=s.d(keep);
s.count=s.count(keep);
end
