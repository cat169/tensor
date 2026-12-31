function [M_A, M_C, M_D, info] = init_known_B_ls(Y, B)
% 输入已统一归一化的四阶观测和全部 BS 响应，输出三组初始均值。
% info 保存逐列解混结果、复尺度及分段耗时，供离线核验。

%% 沿 BS 维解混，剩余维度按 UE、配置、频率依次排列
timer = tic;
[NU, NB, G, K] = size(Y);
Y_B = reshape(permute(Y, [2 1 3 4]), NB, []);
S = B \ Y_B;
info.ls_seconds = toc(timer);
info.components = S;

%% 各候选的三个模式独立求首个左奇异向量
timer = tic;
L = size(B, 2);
M_A = zeros(NU, L);
M_C = zeros(G, L);
M_D = zeros(K, L);
info.alpha = zeros(1, L);
for l = 1:L
    T = reshape(S(l, :), [NU G K]);
    [U_A, ~, ~] = svd(reshape(T, NU, []), 'econ');
    [U_C, ~, ~] = svd(reshape(permute(T, [2 1 3]), G, []), 'econ');
    [U_D, ~, ~] = svd(reshape(permute(T, [3 1 2]), K, []), 'econ');
    a = U_A(:, 1);
    c = U_C(:, 1);
    d = U_D(:, 1);

    % 外积不共轭，复尺度取 Hermitian 内积，相位全部由 A 承担。
    Q = a .* c.' .* reshape(d, 1, 1, K);
    alpha = Q(:)' * T(:);
    r = abs(alpha)^(1 / 3);
    M_A(:, l) = r * exp(1i * angle(alpha)) * a;
    M_C(:, l) = r * c;
    M_D(:, l) = r * d;
    info.alpha(l) = alpha;
end
info.hosvd_seconds = toc(timer);
info.factors = {M_A, B, M_C, M_D};
end
