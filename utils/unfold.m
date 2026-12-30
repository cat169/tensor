function U = unfold(Y,n)
% 第 n 维移到首位，其余维保持列主序。
order={[1 2 3 4],[2 1 3 4],[3 1 2 4],[4 1 2 3]};
U=reshape(permute(Y,order{n}),size(Y,n),[]);
end
