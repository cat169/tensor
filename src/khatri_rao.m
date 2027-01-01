function product = khatri_rao(left, middle, right)
% 三个同列数矩阵逐列作 Kronecker 积，最右矩阵的行下标变化最快。
num_rows = size(left, 1) * size(middle, 1) * size(right, 1);
num_cols = size(left, 2);
product = zeros(num_rows, num_cols);

for r = 1:num_cols
    product(:, r) = kron(left(:, r), kron(middle(:, r), right(:, r)));
end
end

