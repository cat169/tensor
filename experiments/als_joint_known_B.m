function snapshots = als_joint_known_B(Y, info, max_iter)
% 原始四阶观测联合拟合。输入归一化 Y、共同初值和轮数。
% 每行输出一轮 A、B、C、D，沿用正式算法的快照格式。
[A, B, C, D] = info.factors{:};
snapshots = cell(max_iter, 4);
[NU, ~, G, K] = size(Y);
Y_A = reshape(Y, NU, []);
Y_C = reshape(permute(Y, [3 1 2 4]), G, []);
Y_D = reshape(permute(Y, [4 1 2 3]), K, []);

%% 联合更新，复数外积的两侧转置均不取共轭
for iter = 1:max_iter
    Z_A = khatri_rao(D, C, B);
    A = (Z_A \ Y_A.').';
    Z_C = khatri_rao(D, B, A);
    C = (Z_C \ Y_C.').';
    Z_D = khatri_rao(C, B, A);
    D = (Z_D \ Y_D.').';

    % 三列范数统一为几何平均，保持每条路径的外积。
    norms = [vecnorm(A); vecnorm(C); vecnorm(D)];
    active = all(norms > 0, 1);
    ratios = prod(norms(:, active), 1).^(1 / 3) ./ norms(:, active);
    A(:, active) = A(:, active) .* ratios(1, :);
    C(:, active) = C(:, active) .* ratios(2, :);
    D(:, active) = D(:, active) .* ratios(3, :);
    snapshots(iter, :) = {A, B, C, D};
end
end
