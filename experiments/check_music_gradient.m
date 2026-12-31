function [clean, checks] = check_music_gradient()
% 用无噪声配置与独立 Kronecker 响应检验正式 SQP 梯度，返回恢复与差分表。
addpath('src')
old = rng;
restore = onCleanup(@() rng(old));
cfg = config();
rng(cfg.random_seed, 'twister')
[~, Omega, t] = generate_signal(cfg);
fit = rmfield(cfg, {'path_status','ue_position','snr_db'});
[p, info] = estimate_parameters(t.A, t.C, t.D, Omega, 1:5, fit);
clean = table((1:5).', 'VariableNames', {'ris'});
for name = ["phi_u" "tau" "phi_x" "phi_z"]
    ref = t.(name);
    ref = ref(end - 4:end);
    est = p.(name);
    if name == "tau"
        ref = ref * 1e9;
        est = est * 1e9;
        name = "tau_ns";
    end
    clean.(name + "_true") = ref.';
    clean.(name + "_est") = est.';
    clean.(name + "_abs") = abs(est - ref).';
end
assert(all(p.valid) && max(clean.phi_u_abs) < 1e-6 && max(clean.tau_ns_abs) < 1e-4)
assert(max(hypot(clean.phi_x_abs, clean.phi_z_abs)) < 1e-5)
points = [0 0.25 -0.42 0.77 -0.91; 0 -0.38 0.63 0.14 -0.21];
step = 1e-6;
rows = zeros(25, 8);
for l = 1:5
    W = Omega(:, :, l);
    y = t.C(:, l) / norm(t.C(:, l));
    [~, r, fun] = estimate_ris_phase(y, W, l, fit);
    assert(info.ris{l}.score(info.ris{l}.winner) >= info.ris{l}.score(1))
    score = @(u) independent_score(u, W, y, r.mu, fit);
    offset = cfg.ue_position - cfg.ris_positions(:, l);
    assert(abs(score(offset([1 3]) / norm(offset)) - 1) < 1e-12)
    for j = 1:5
        u = points(:, j);
        [loss, grad] = fun(u);
        assert(abs(loss + score(u) - 1) < 1e-12)
        H = step * eye(2);
        diff = zeros(2, 1);
        for k = 1:2
            diff(k) = (score(u - H(:, k)) - score(u + H(:, k))) / (2 * step);
        end
        rows(5 * (l - 1) + j, :) = [l u.' grad.' diff.' norm(diff - grad, Inf)];
    end
end
checks = array2table(rows, 'VariableNames', {'ris','x','z','gx','gz','fd_x','fd_z','max_diff'});
assert(max(checks.max_diff) < 1e-7)
end

function s = independent_score(u, W, y, mu, cfg)
% 直接按信号模型构造谱分数，不调用正式优化目标。
phi = mu + 2 * pi * cfg.spacing / cfg.wavelength * u;
ax = exp(1i * (0:cfg.Nx-1).' * phi(1));
az = exp(1i * (0:cfg.Nz-1).' * phi(2));
h = W.' * kron(az, ax);
s = abs(h' * y)^2 / norm(h)^2;
end
