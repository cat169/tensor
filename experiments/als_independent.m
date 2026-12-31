function snapshots = als_independent(Y, info, max_iter)
% 逐路径拟合 LS 解混后的三阶张量。输入归一化 Y、共同初值和轮数。
% 每行输出一轮 A、B、C、D，沿用正式算法的快照格式。
[A, B, C, D] = info.factors{:};
snapshots = cell(max_iter, 4);
[NU, ~, G, K] = size(Y);
%% 各列仅使用自己的三阶观测
for iter = 1:max_iter
    for l = 1:size(B, 2)
        T = reshape(info.components(l, :), [NU G K]);
        U_A = reshape(T, NU, []);
        U_C = reshape(permute(T, [2 1 3]), G, []);
        U_D = reshape(permute(T, [3 1 2]), K, []);
        A(:, l) = fit_column(U_A, kron(D(:, l), C(:, l)));
        C(:, l) = fit_column(U_C, kron(D(:, l), A(:, l)));
        D(:, l) = fit_column(U_D, kron(C(:, l), A(:, l)));
    end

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

function x = fit_column(U, z)
% 零设计向量时选最小范数解。
if norm(z) == 0
    x = zeros(size(U, 1), 1);
else
    x = U * conj(z) / (z' * z);
end
end
