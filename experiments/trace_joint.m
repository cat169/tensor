function [M_A, M_C, M_D, active, H_est, noise_var, norms, relative_energy, scale, track] = trace_joint(Y, cfg)
% 由物理观测输出三个归一化因子、判决掩码、物理信道与复噪声方差。

%% 1. 统一 RMS 归一化和模式展开，其余维度保持原顺序
[NU, NB, G, K] = size(Y);
scale = norm(Y(:)) / sqrt(numel(Y));
Y = Y / scale;

Y_A = reshape(Y, NU, []);
Y_C = reshape(permute(Y, [3 1 2 4]), G, []);
Y_D = reshape(permute(Y, [4 1 2 3]), K, []);

%% 2. 根据已知几何生成全部候选 RIS 的基站响应
bs_offset = cfg.ris_positions - cfg.bs_position;
bs_direction = bs_offset ./ vecnorm(bs_offset);
phi_b = 2 * pi * cfg.spacing / cfg.wavelength * bs_direction(2, :);
B = exp(1i * (0:NB-1).' * phi_b);
G_B = B' * B;
R = size(B, 2);

%% 沿 BS 维解混，剩余维度按 UE、配置、频率依次排列
Y_B = reshape(permute(Y, [2 1 3 4]), NB, []);
S = B \ Y_B;

%% 各候选的三个模式独立求首个左奇异向量
L = size(B, 2);
M_A = zeros(NU, L);
M_C = zeros(G, L);
M_D = zeros(K, L);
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
end

G_A = M_A' * M_A + NU * eye(R);
G_C = M_C' * M_C + G * eye(R);
G_D = M_D' * M_D + K * eye(R);

shared_shape = cfg.prior_shape + (NU + G + K);
lambda = shared_shape ./ (cfg.initial_shared_rate * ones(R, 1));
Lambda = diag(lambda);
gamma = numel(Y) / cfg.initial_noise_rate;

%% 3. 顺序更新，后续因子直接使用本轮已更新的均值和二阶矩
% 行变量按普通转置排列。Sigma 用 .'，均值的 Gram 矩阵用 '。
% 诊断副本只记录指定轮次的相对能量和共享精度。
steps = [1 5 10 20 50 75 100];
track = zeros(R, 14);
for iter = 1:cfg.max_iter
    %% 3.1 用户端因子 A
    Z_A = khatri_rao(M_D, M_C, B);
    G_ZA = G_D .* G_C .* G_B;

    precision_A = gamma * G_ZA + Lambda;
    Sigma_A = precision_A \ eye(R);
    M_A = gamma * Y_A * conj(Z_A) * Sigma_A.';
    G_A = M_A' * M_A + NU * Sigma_A.';

    %% 3.2 RIS 配置因子 C
    Z_C = khatri_rao(M_D, B, M_A);
    G_ZC = G_D .* G_B .* G_A;

    precision_C = gamma * G_ZC + Lambda;
    Sigma_C = precision_C \ eye(R);
    M_C = gamma * Y_C * conj(Z_C) * Sigma_C.';
    G_C = M_C' * M_C + G * Sigma_C.';

    %% 3.3 子载波时延因子 D
    Z_D = khatri_rao(M_C, B, M_A);
    G_ZD = G_C .* G_B .* G_A;

    precision_D = gamma * G_ZD + Lambda;
    Sigma_D = precision_D \ eye(R);
    M_D = gamma * Y_D * conj(Z_D) * Sigma_D.';
    G_D = M_D' * M_D + K * Sigma_D.';

    %% 3.4 共享精度
    column_energy = real(diag(G_A + G_C + G_D));
    shared_rate = cfg.prior_rate + column_energy;
    lambda = shared_shape ./ shared_rate;

    %% 3.5 噪声精度
    % C、D 已改变，必须重算第一模式设计矩阵。
    Z_A = khatri_rao(M_D, M_C, B);
    gram_product = G_A .* G_B .* G_C .* G_D;
    cross_term = real(trace(Z_A.' * (Y_A' * M_A)));

    noise_rate = norm(Y_A, 'fro')^2 - 2 * cross_term + real(sum(gram_product(:)));
    gamma = numel(Y_A) / noise_rate;

    Lambda = diag(lambda);
    k = find(steps == iter);
    if ~isempty(k)
        amp = vecnorm(M_A) .* vecnorm(B) .* vecnorm(M_C) .* vecnorm(M_D);
        track(:, k) = ((amp / max(amp)).^2).';
        track(:, k + 7) = lambda;
    end
end
noise_var = scale^2 / gamma;

%% 4. 末轮相对能量判决及物理尺度重构
norms = [vecnorm(M_A, 2, 1); vecnorm(B, 2, 1); vecnorm(M_C, 2, 1); vecnorm(M_D, 2, 1)];
live = all(norms > 0, 1);
relative_energy = zeros(1, size(norms, 2));
if any(live)
    % 二进制对数拆分保留尾数，避免能量连乘下溢及 log/exp 往返的边界误差。
    [fraction, exponent] = log2(norms(:, live));
    power = sum(exponent, 1);
    amplitude = pow2(prod(fraction, 1), power - max(power));
    relative_energy(live) = (amplitude / max(amplitude)).^2;
end
track(:, 7) = relative_energy.';
active = relative_energy > cfg.energy_threshold;

Z = khatri_rao(M_D(:, active), M_C(:, active), B(:, active));
H_est = reshape(scale * (M_A(:, active) * Z.'), size(Y));
end
