function [M_A, B, M_C, M_D, history, snapshots, info] = vbcp_known_B(Y, cfg, initial)
% 输入 Y 为不含 LoS 的物理尺度观测，cfg 提供已知几何及推断参数。
% 可选初始化函数接收归一化 Y 和 B，返回三个指定均值及诊断信息。
% 输出 A、C、D 的归一化后验均值和保留的已知 B 列。
% history.column_ids 对应原始 RIS 编号。推导见 docs/vbcp-known-B.md。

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

% 只有 A、C、D 具有随机均值和单位初始行协方差。
if nargin == 2
    info = struct();
    M_A = complex_normal(NU, R);
    M_C = complex_normal(G, R);
    M_D = complex_normal(K, R);
else
    [M_A, M_C, M_D, info] = initial(Y, B);
end

G_A = M_A' * M_A + NU * eye(R);
G_C = M_C' * M_C + G * eye(R);
G_D = M_D' * M_D + K * eye(R);

shared_shape = cfg.prior_shape + (NU + G + K);
lambda = shared_shape ./ (cfg.initial_shared_rate * ones(R, 1));
Lambda = diag(lambda);
gamma = numel(Y) / cfg.initial_noise_rate;

column_ids = 1:R;
exceed_count = zeros(R, 1);
history.rank = zeros(cfg.max_iter, 1);
history.noise_precision = zeros(cfg.max_iter, 1);
history.shared_precision = nan(cfg.max_iter, R);
history.deleted_ids = cell(cfg.max_iter, 1);

%% 3. 顺序更新，后续因子直接使用本轮已更新的均值和二阶矩
% 行变量按普通转置排列。Sigma 用 .'，均值的 Gram 矩阵用 '。
% 第六输出仅供实验离线评分，按轮保存剪枝后的因子。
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

    %% 3.6 连续超限才剪枝，四个模式共用同一组列号
    if cfg.prune_enable && iter >= cfg.prune_start
        high_precision = lambda / min(lambda) > cfg.prune_threshold;
        exceed_count = (exceed_count + 1) .* high_precision;
        keep = exceed_count < cfg.prune_patience;

        if any(~keep)
            history.deleted_ids{iter} = column_ids(~keep);
            column_ids = column_ids(keep);
            exceed_count = exceed_count(keep);
            lambda = lambda(keep);
            R = sum(keep);

            M_A = M_A(:, keep);
            B = B(:, keep);
            M_C = M_C(:, keep);
            M_D = M_D(:, keep);

            % 下一轮由二阶矩重算协方差，只需同步保留二阶矩的行与列。
            G_A = G_A(keep, keep);
            G_B = G_B(keep, keep);
            G_C = G_C(keep, keep);
            G_D = G_D(keep, keep);
        end
    end
    Lambda = diag(lambda);

    %% 3.7 按初始列号保存活跃精度，被删列从当轮起记 NaN
    if nargout > 5
        snapshots(iter, :) = {M_A, B, M_C, M_D};
    end
    history.rank(iter) = R;
    history.shared_precision(iter, column_ids) = lambda.';
    history.noise_precision(iter) = gamma / history.scale^2;
end

history.column_ids = column_ids;
end
