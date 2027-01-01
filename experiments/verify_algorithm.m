function verify_algorithm()
% 在全路径、非连续编号和单路径场景验证索引、物理尺度与几何导数。
root = fileparts(fileparts(mfilename('fullpath')));
old_path = path;
old_rng = rng;
restore_path = onCleanup(@() path(old_path));
restore_rng = onCleanup(@() rng(old_rng));
addpath(root, fullfile(root, 'src'));
[cfg, sim] = config();
for mask = [1 1 1 1 1; 1 0 0 0 1; 0 0 1 0 0].'
    sim.path_status = mask.';
    rng(sim.random_seed, 'twister');
    [Y, Omega, truth] = generate_signal(cfg, sim);
    ids = find(mask).';
    assert(isequal(truth.active_ids, ids))
    S = channel_response(truth, Omega, cfg);
    ref = truth.channel(:);
    assert(norm(S * truth.rho(ids).' - ref) / norm(ref) < 1e-10)
    J = channel_fim(truth, Omega, cfg);
    p = sim.ue_position;
    [peb, ~, H] = position_peb(J, ids, p, cfg);
    assert(isfinite(peb) && peb > 0)
    assert(norm(position_geometry(truth, cfg) - p) < 1e-8)
    for axis = eye(3)
        step = 1e-4 * axis;
        diff = model(p + step, ids, cfg) - model(p - step, ids, cfg);
        assert(norm(diff / 2e-4 - H * axis) < 1e-7)
    end
    start = p + [0.1; -0.1; 0.2];
    assert(norm(position_nls(truth, start, cfg) - p) < 1e-5)
    assert(norm(position_wnls(truth, start, J, cfg) - p) < 1e-5)

    %% 同一观测下验证推断输出，不借用真实掩码
    [A, C, D, active, estimate, variance] = vbcp(Y, cfg);
    est = estimate_parameters(Y, A, C, D, active, Omega, variance, cfg);
    assert(isequal(est.active_ids, find(active)))
    assert(all(isnan(est.rho(~active))))
    assert(all(isfinite(est.rho(active))) && any(active))
    assert(variance > 0 && all(isfinite(estimate(:))))
    design = channel_response(est, Omega, cfg);
    residual = Y(:) - design * est.rho(active).';
    assert(norm(design' * residual) < 1e-9 * norm(design, 'fro') * norm(Y(:)))
    disp(est.active_ids)
end
disp('正式算法自检通过')
end

function h = model(p, ids, cfg)
% 与位置无关的第一跳常数在差分中抵消。
offset = p - cfg.ris_positions(:, ids);
r = vecnorm(offset);
u = offset ./ r;
q = 2 * pi * cfg.spacing / cfg.wavelength;
h = [r; -q * u(2, :); q * u(1, :); q * u(3, :)];
h = h(:);
end
