function verify_music()
% 无噪声流形与索引自检。使用 MATLAB R2022a 和 Optimization Toolbox。
old = rng;
restore = onCleanup(@() rng(old));
addpath('src')
assert(license('test', 'Optimization_Toolbox') && exist('fmincon', 'file') == 2)
cfg = config();
rng(cfg.random_seed, 'twister')
[~, Omega, t] = generate_signal(cfg);
fit = rmfield(cfg, {'path_status','ue_position','snr_db'});
assert(isequal(t.path_ids, 1:cfg.L))
A = t.A;
C = t.C;
D = t.D;
for ids = {1:5, [1; 5], []}
    I = reshape(ids{1}, 1, []);
    [p, info] = estimate_parameters((2 - 3i) * A, -4i * C, (1 + 2i) * D, Omega, ids{1}, fit);
    assert(isequal(p.active_ids, I))
    assert(isequal(p.valid, ismember(1:cfg.L, I)))
    values = [p.phi_u; p.tau; p.phi_x; p.phi_z];
    assert(all(isnan(values(:, ~p.valid)), 'all'))
    for l = I
        assert(abs(angle(exp(1i * (p.phi_u(l) - t.phi_u(l + 1))))) < 1e-6)
        assert(abs(p.tau(l) - t.tau(l + 1)) < 1e-13)
        assert(norm([p.phi_x(l) - t.phi_x(l); p.phi_z(l) - t.phi_z(l)]) < 1e-5)
        r = info.ris{l};
        assert(norm(r.uv) <= 1 + 1e-12)
        assert(r.score(r.winner) >= r.score(1) && r.score(r.winner) > 1 - 1e-9)
        assert(info.ue{l}.score > 1 - 1e-10 && info.delay{l}.score > 1 - 1e-10)
    end
end

%% 构造周期接缝、第一跳下界、圆周非轴向点和零方向列
l = 2;
offset = cfg.bs_position - cfg.ris_positions(:, l);
q = 2 * pi * cfg.spacing / cfg.wavelength;
mu = q * offset([1 3]) / norm(offset);
u = [0.6; -0.8];
phase = mu + q * u;
ax = exp(1i * (0:cfg.Nx-1).' * phase(1));
az = exp(1i * (0:cfg.Nz-1).' * phase(2));
C(:, l) = Omega(:, :, l).' * kron(az, ax);
tau = norm(offset) / cfg.c;
D(:, l) = exp(-2i * pi * cfg.delta_f * (0:cfg.K-1).' * tau);
A(:, l) = exp(1i * (0:cfg.NU-1).' * (pi - 1e-4));
[p, diag] = estimate_parameters(A, C, D, Omega, l, fit);
assert(abs(p.phi_u(l) - (pi - 1e-4)) < 1e-6)
assert(abs(p.tau(l) - tau) < 1e-13)
assert(norm(diag.ris{l}.uv - u) < 1e-5)
C(:, l) = 0;
p = estimate_parameters(A, C, D, Omega, l, fit);
assert(~p.valid(l) && isnan(p.phi_x(l)) && isnan(p.phi_z(l)))
disp('MUSIC 无噪声与边界自检通过')
end
