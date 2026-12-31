function z = array_spaces(r,steps)
% 行为组别、轮次、因子。对完整后验均值求列空间，不做真值筛列。
for f=1:4
    Q=basis(r.truth.F{f});
    z.trueDim(f)=size(Q,2);
    key=['M' char(64+f)];
    for g=1:size(r.states,1)
        for k=1:numel(steps)
            M=r.states{g,steps(k)}.(key);
            U=basis(M);
            z.dim(g,k,f)=size(U,2);
            z.distance(g,k,f)=norm(Q*Q'-U*U','fro');
            z.zero(g,k,f)=~any(M(:));
            % 零空间没有主角度；奇异值仅在反余弦前限制浮点越界。
            if size(U,2)==0
                z.angle(g,k,f)=NaN;
            else
                z.angle(g,k,f)=acosd(min(1,min(svd(Q'*U))));
            end
        end
    end
end
end

function Q=basis(M)
% 与数值秩默认容差一致，取有效左奇异向量。
[U,S,~]=svd(M,'econ');
d=diag(S);
Q=U(:,d>max(size(M))*eps(max(d)));
end
