function [M_A, B, M_C, M_D, history, snapshots, info] = vbcp_proposed(Y, cfg)
% 无 LoS 的物理尺度四阶观测及已知几何、推断参数输入。
% 返回全列归一化因子，history.active_ids 仅选取末轮有效 RIS。
% 第六、七输出分别为逐轮因子与 LS/HOSVD 初始化诊断。

%% 1. 统一 RMS 归一化和模式展开，其余维度保持原顺序
[NU, NB, G, K] = size(Y);
history.scale = norm(Y(:)) / sqrt(numel(Y));
Y = Y / history.scale;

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

[M_A, M_C, M_D, info] = init_known_B_ls(Y, B);

G_A = M_A' * M_A + NU * eye(R);
G_C = M_C' * M_C + G * eye(R);
G_D = M_D' * M_D + K * eye(R);

shared_shape = cfg.prior_shape + (NU + G + K);
lambda = shared_shape ./ (cfg.initial_shared_rate * ones(R, 1));
Lambda = diag(lambda);
gamma = numel(Y) / cfg.initial_noise_rate;

history.noise_precision = zeros(cfg.max_iter, 1);
history.shared_precision = nan(cfg.max_iter, R);

%% 3. 顺序更新，后续因子直接使用本轮已更新的均值和二阶矩
% 行变量按普通转置排列。Sigma 用 .'，均值的 Gram 矩阵用 '。
% 第六输出仅供实验离线评分，按轮保存完整因子。
if nargout > 5
    snapshots = cell(cfg.max_iter, 4);
end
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

    if nargout > 5
        snapshots(iter, :) = {M_A, B, M_C, M_D};
    end
    history.shared_precision(iter, :) = lambda.';
    history.noise_precision(iter) = gamma / history.scale^2;
end

%% 4. 末轮统一判决，所有因子保留原始列顺序
history.column_ids = 1:R;
[history.active, history.active_ids, history.relative_energy] = ...
    detect_paths(M_A, B, M_C, M_D, cfg.energy_threshold);
history.estimated_rank = numel(history.active_ids);
end
