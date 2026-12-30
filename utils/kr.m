function Z = kr(X,Y,W)
% 三个同列数矩阵的逐列 Kronecker 积，W 行索引最快。
Z=zeros(size(X,1)*size(Y,1)*size(W,1),size(X,2));
for r=1:size(X,2)
    Z(:,r)=kron(X(:,r),kron(Y(:,r),W(:,r)));
end
end
