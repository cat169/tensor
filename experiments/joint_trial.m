function [paths, fits, blocks, pair] = joint_trial(t, cfg, condition, scene, trial)
% 单样本重放及六组定位。输出逐径与逐方法数值行、信息块和距离矩阵。
rng(t.seed, 'twister')
[Y, Omega, truth] = generate_signal(cfg, condition);
assert(isequaln(rmfield(truth, 'channel'), t.truth))
[A, C, D, active, H, noise, norms, eta, scale, track] = trace_joint(Y, cfg);
e = t.est;
ids = e.active_ids;
assert(isequal(active, e.active) && noise == e.noise_var)
assert(norm(H(:) - truth.channel(:))^2 / norm(truth.channel(:))^2 == t.nmse)
S = channel_response(e, Omega, cfg);
assert(isequal((S \ Y(:)).', e.rho(ids)))
keep = find(active & truth.active);
key = [scene condition.snr_db trial t.seed t.missed t.false_alarm t.peb_m];
fits = nan(6, 24);
for j = 1:6
    mode = char(64 + j);
    oracle = [];
    if mode == 'B' || mode == 'C'
        oracle = keep;
        if isempty(keep)
            continue
        end
    end
    [row, info, xyz] = joint_fit(e, Omega, cfg, Y, mode, oracle, t.true_position);
    fits(j, :) = row;
    if j == 1
        J = info;
        points = xyz;
        assert(isequal(row(7:9).', t.position) && row(18) == t.exitflag)
    end
end
fits = [repmat(key, 6, 1) (1:6).' fits];

%% 物理功率及检出路径几何诊断
energy = prod(norms.^2, 1);
lambda = track(:, end);
paths = [repmat(key, cfg.L, 1) (1:cfg.L).' truth.active.' active.' norms.' ...
    energy.' eta.' 10 * log10(eta.') lambda lambda / min(lambda) ...
    repmat(noise, cfg.L, 1) scale^2 * energy.' / numel(Y) / noise track];
power = abs(e.rho(ids)).^2 .* vecnorm(S).^2 / numel(Y);
g = nan(cfg.L, 19);
blocks = nan(4, 4, cfg.L);
pair = nan(cfg.L);
[~, ~, jac] = position_peb(J, ids, mean(points, 2), cfg);
score = @(a, b) abs(a' * b)^2 / (norm(a)^2 * norm(b)^2);
for i = 1:numel(ids)
    l = ids(i);
    k = 4 * (i - 1) + (1:4);
    blocks(:, :, l) = J(k, k);
    tr = trace(jac(k, :).' * J(k, k) * jac(k, :));
    pair(l, ids) = vecnorm(points - points(:, i));
    others = points(:, ids ~= l);
    dist = NaN;
    if ~isempty(others)
        % 修正 Weiszfeld 迭代，处理几何中位数落在样本点的情形。
        m = mean(others, 2);
        for step = 1:1000
            d = vecnorm(others - m);
            use = d > 0;
            if ~any(use)
                break
            end
            r = sum((others(:, use) - m) ./ d(use), 2);
            if norm(r) <= nnz(~use)
                break
            end
            move = (1 - nnz(~use) / norm(r)) * r / sum(1 ./ d(use));
            m = m + move;
            if norm(move) < 1e-10
                break
            end
        end
        dist = norm(points(:, i) - m);
    end
    offset = cfg.bs_position - cfg.ris_positions(:, l);
    nu = [e.phi_x(l); e.phi_z(l)] - pi * offset([1 3]) / norm(offset);
    eps_dir = abs((sum(nu.^2) + e.phi_u(l)^2) / pi^2 - 1);
    u = exp(1i * (0:cfg.NU - 1).' * e.phi_u(l));
    f = exp(-2i * pi * cfg.delta_f * (0:cfg.K - 1).' * e.tau(l));
    x = exp(1i * (0:cfg.Nx - 1).' * e.phi_x(l));
    z = exp(1i * (0:cfg.Nz - 1).' * e.phi_z(l));
    b = Omega(:, :, l).' * kron(z, x);
    g(l, :) = [real(e.rho(l)) imag(e.rho(l)) abs(e.rho(l))^2 power(i) ...
        power(i) / max(power) e.phi_u(l) e.phi_x(l) e.phi_z(l) e.tau(l) * 1e9 ...
        eps_dir e.phi_u(l) >= 0 points(:, i).' dist tr ...
        score(A(:, l), u) score(D(:, l), f) score(C(:, l), b)];
end
paths = [paths g];
end
