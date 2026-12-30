function col = hungarian(W)
% 方阵最大权匹配，返回各行对应列。第 1 个槽为增广起点。
n=size(W,1);
u=zeros(n,1); v=zeros(n+1,1); p=zeros(n+1,1);
for i=1:n
    p(1)=i;
    j=1;
    used=false(n+1,1);
    slack=inf(n+1,1);
    prev=zeros(n+1,1);
    while p(j)~=0
        used(j)=true;
        r=p(j);
        k=find(~used);
        cost=-W(r,k-1).'-u(r)-v(k);
        better=cost<slack(k);
        slack(k(better))=cost(better);
        prev(k(better))=j;
        [step,j]=min(slack);
        u(p(used))=u(p(used))+step;
        v(used)=v(used)-step;
        slack(~used)=slack(~used)-step;
        slack(used)=inf;
    end
    while j~=1
        p(j)=p(prev(j));
        j=prev(j);
    end
end
col=zeros(n,1);
col(p(2:end))=1:n;
end
