function checks = verify_position()
% 单样本核验米制导数、消元、位置雅可比及无噪声解，返回最大相对误差。
addpath('src')
previous = rng;
restore = onCleanup(@() rng(previous));
cfg = config();
fit = rmfield(cfg, {'ue_position','path_status','snr_db'});
rng(cfg.random_seed, 'twister')
[~, W, t] = generate_signal(cfg);
p = cfg.ue_position;
a.active_ids = t.path_ids;
a.tau = t.tau(2:end);
a.phi_u = t.phi_u(2:end);
a.phi_x = t.phi_x;
a.phi_z = t.phi_z;
rho = t.rho(a.active_ids + 1).';
v = t.noise_variance;
[J, ~, S, D] = channel_fim(a, W, fit, v, [], rho);
relative = @(x, y) norm(x(:) - y(:)) / norm(y(:));
checks.channel = relative(S * rho, t.channel);
assert(abs(v * numel(t.channel) * 10^(cfg.snr_db / 10) / norm(t.channel(:))^2 - 1) < 1e-12)
assert(relative(t.pilot * t.pilot', cfg.T * eye(cfg.T)) < 1e-12)
%% 单径独立合成，时延用秒扰动，导数转回每米。
fields = ["tau" "phi_u" "phi_x" "phi_z"];
steps = [1e-5 / cfg.c 1e-6 1e-6 1e-6];
errors = zeros(cfg.L, 4);
for l = a.active_ids
    for k = 1:4
        name = fields(k);
        plus = a;
        minus = a;
        plus.(name)(l) = a.(name)(l) + steps(k);
        minus.(name)(l) = a.(name)(l) - steps(k);
        wave = @(b) response(b, W(:, :, l), t.B(:, l), fit, l);
        fd = rho(l) * (wave(plus) - wave(minus)) / (2 * steps(k));
        if k == 1
            fd = fd / cfg.c;
        end
        errors(l, k) = relative(fd, D(:, 4 * (l - 1) + k));
    end
end
checks.derivatives = max(errors, [], 1);
%% 完整实参数矩阵消去增益实部和虚部。
G = [D S 1i * S];
F = 2 / v * real(G' * G);
i = 1:size(D, 2);
j = size(D, 2) + 1:size(G, 2);
schur = F(i, i) - F(i, j) * (F(j, j) \ F(j, i));
checks.schur = relative(J, schur);
[peb, C, H] = position_peb(J, a.active_ids, p, fit);
step = 1e-4 * eye(3);
Hfd = zeros(size(H));
for k = 1:3
    Hfd(:, k) = (model(p + step(:, k), fit) - model(p - step(:, k), fit)) / 2e-4;
end
checks.jacobian = relative(H, Hfd);
checks.peb = peb;
checks.covariance = relative(C, (Hfd.' * schur * Hfd) \ eye(3));
[Jls, gain] = channel_fim(a, W, fit, 1, t.channel);
checks.gain = relative(gain, rho);
initial = position_geometry(a, fit);
[n, fn] = position_nls(a, fit, initial);
[w, fw] = position_wnls(a, fit, initial, Jls);
checks.position = vecnorm([initial n w] - p);
disp(checks)
assert(fn > 0 && fw > 0 && max(checks.position) < 1e-7)
assert(max([checks.channel checks.gain checks.schur]) < 1e-10)
assert(max([checks.derivatives checks.jacobian checks.covariance]) < 1e-7)
end

function s = response(a, W, B, cfg, l)
% 通过多维外积检查列优先顺序及复相位。
v = @(n, x) exp(1i * (0:n - 1).' * x);
u = v(cfg.NU, a.phi_u(l));
b = W.' * kron(v(cfg.Nz, a.phi_z(l)), v(cfg.Nx, a.phi_x(l)));
d = v(cfg.K, -2 * pi * cfg.delta_f * a.tau(l));
X = (u * B.') .* reshape(b, 1, 1, []) .* reshape(d, 1, 1, 1, []);
s = X(:);
end

function h = model(p, cfg)
% 从收发端指向 RIS 的方向构造米制信道参数。
b = cfg.ris_positions - cfg.bs_position;
u = cfg.ris_positions - p;
q = 2 * pi * cfg.spacing / cfg.wavelength;
phase = -q * (b ./ vecnorm(b) + u ./ vecnorm(u));
y = [vecnorm(b) + vecnorm(u); q * u(2, :) ./ vecnorm(u); phase([1 3], :)];
h = y(:);
end
