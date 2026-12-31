function verify_known_B()
% 无输入输出。核对单列第一轮精度和多列剪枝后的物理编号。
root = fileparts(fileparts(mfilename('fullpath')));
original_path = path;
restore_path = onCleanup(@() path(original_path));
addpath(root, fullfile(root, 'src'));

%% 单个 RIS，直接按标量后验核对两种精度
cfg = config();
cfg.ris_positions = cfg.ris_positions(:, 1);
cfg.L = 1;
cfg.path_status = [0 1];
cfg.max_iter = 1;
rng(cfg.random_seed, 'twister');
Y = generate_signal(cfg);
seed = rng;
[A, B, C, D, history] = vbcp_known_B(Y, cfg);

rng(seed);
complex_normal(cfg.NU, 1);
C0 = complex_normal(cfg.G, 1);
D0 = complex_normal(cfg.K, 1);
shape = cfg.prior_shape + cfg.NU + cfg.G + cfg.K;
lambda = shape / cfg.initial_shared_rate;
gamma = numel(Y) / cfg.initial_noise_rate;
g_C = norm(C0)^2 + cfg.G;
g_D = norm(D0)^2 + cfg.K;
g_B = norm(B)^2;
g_A = norm(A)^2 + cfg.NU / (lambda + gamma * g_B * g_C * g_D);
g_C = norm(C)^2 + cfg.G / (lambda + gamma * g_A * g_B * g_D);
g_D = norm(D)^2 + cfg.K / (lambda + gamma * g_A * g_B * g_C);
expected_lambda = shape / (cfg.prior_rate + g_A + g_C + g_D);
assert(abs(history.shared_precision(1) / expected_lambda - 1) < 1e-9);

estimate = kron(D, kron(C, kron(B, A)));
residual = Y(:) / history.scale - estimate;
rate = norm(residual)^2 + g_A * g_B * g_C * g_D - norm(estimate)^2;
expected_gamma = numel(Y) / rate / history.scale^2;
assert(abs(history.noise_precision(1) / expected_gamma - 1) < 1e-9);

%% 多列测试仅为触发剪枝而降低门限，不用于评价检测性能
cfg = config();
cfg.max_iter = 3;
cfg.prune_start = 1;
cfg.prune_patience = 1;
cfg.prune_threshold = 1;
rng(cfg.random_seed, 'twister');
[Y, ~, truth] = generate_signal(cfg);
cfg.ue_position = nan(3, 1);
cfg.path_status = nan(1, cfg.L + 1);
[~, B, ~, ~, history] = vbcp_known_B(Y, cfg);
ids = history.column_ids;
assert(isscalar(ids));
assert(norm(B - truth.B(:, ids)) < 1e-10);
assert(isequal(find(isfinite(history.shared_precision(end, :))), ids));
assert(all(isfinite(history.noise_precision)));
disp('固定 B 的精度与列编号核验通过。');
end
