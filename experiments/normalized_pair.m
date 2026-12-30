function r = normalized_pair(base,c)
% 复制同一试验的原始输入，仅对整个观测张量应用一个尺度。
r=base;
Y=base.Y;
scale=norm(Y(:))/sqrt(numel(Y));
Y_norm=Y/scale;
r.scale=scale;
r.same=true;
a=c.alg;
for g=1:3
    F=r.initial;
    if g==1
        F=cellfun(@(x) x(:,1:c.rank),F,'UniformOutput',false);
    end
    a.prune=g==3;
    h=vbcp(Y_norm,a,F);
    for i=1:a.rounds
        s=h{i};
        % 匹配与因子误差不受统一尺度影响，仅重算原尺度重构误差。
        q=score(s,r.truth);
        X_hat_norm=s.MA*kr(s.MD,s.MC,s.MB).';
        X_hat=scale*X_hat_norm;
        q.v=norm(r.truth.H(:)-X_hat(:))^2/norm(r.truth.H(:))^2;
        q.db=10*log10(q.v);
        r.metrics(g,i)=q;
        r.gamma_original(g,i)=s.gamma_mean/scale^2;
        r.bad(g,i)=~(s.f>0 && isfinite(s.f));
        if g==3 && s.P==c.Rmax
            r.same=r.same && isequaln(rmfield(s,'count'),rmfield(r.states{2,i},'count'));
        end
    end
    r.states(g,:)=h;
end
end
