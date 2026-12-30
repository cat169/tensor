function r = paired(c,m)
% 同一种子只生成一次观测和六列初值，三组分别保存完整轨迹。
r.seed=c.seed+m-1;
rng(r.seed,'twister');
[r.Y,r.truth]=observe(c);
a=c.alg;
r.initial=arrayfun(@(n) cnormal(n,c.Rmax),a.n,'UniformOutput',false);
r.same=true;
for g=1:3
    F=r.initial;
    if g==1
        F=cellfun(@(x) x(:,1:c.rank),F,'UniformOutput',false);
    end
    a.prune=g==3;
    h=vbcp(r.Y,a,F);
    for i=1:a.rounds
        s=h{i};
        r.metrics(g,i)=score(s,r.truth);
        r.bad(g,i)=~(s.f>0 && isfinite(s.f));
        % 首次删除前仅计数器允许不同。
        if g==3 && s.P==c.Rmax
            r.same=r.same && isequaln(rmfield(s,'count'),rmfield(r.states{2,i},'count'));
        end
    end
    r.states(g,:)=h;
end
end
