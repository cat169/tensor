function verify_algorithm()
% 在全路径、非连续编号和单路径场景验证索引、物理尺度与几何导数。
root = fileparts(fileparts(mfilename('fullpath')));
old_path = path;
old_rng = rng;
restore_path = onCleanup(@() path(old_path));
restore_rng = onCleanup(@() rng(old_rng));
addpath(root, fullfile(root, 'src'));
[cfg, sim] = config();
sim.snr_db = 30;
for mask = [1 1 1 1 1; 1 0 1 0 1; 1 0 0 0 1; 0 0 1 0 0].'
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
    for axis = eye(3)
        step = 1e-4 * axis;
        diff = model(p + step, ids, cfg) - model(p - step, ids, cfg);
        assert(norm(diff / 2e-4 - H * axis) < 1e-7)
    end
    assert(norm(position_wnls(truth, Omega, cfg) - p) < 1e-5)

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
%% 混合样本核验，错误状态下的位置仍参与 RMSE
sim.path_status = [1 0 1 0 1];
t.correct = true;
t.missed = 0;
t.false_alarm = 0;
t.nmse = 0.01;
t.invalid_paths = 0;
t.matched = logical(sim.path_status);
t.channel_error = ones(4, 5);
t.channel_error(1, :) = 1e-9;
t.channel_crb = t.channel_error.^2;
t.error_m = 3;
t.peb_m = 2;
t.exitflag = 1;
t.generate_ms = 1;
t.vbcp_ms = 1;
t.music_ls_ms = 1;
t.wnls_ms = 1;
t.bounds_ms = 1;
bad = t;
bad.correct = false;
bad.error_m = 4;
bad.false_alarm = 1;
bad.missed = 1;
bad.matched(1) = false;
row = evaluate_performance([t; bad], 2, sim);
assert(row.correct_rate == 0.5 && row.false_alarm_rate == 0.25)
assert(row.miss_rate == 1 / 6 && row.matched_paths == 5)
assert(row.rmse_m == sqrt(12.5) && row.correct_rmse_m == 3)
assert(abs(row.delay_ns - 1) < 1e-12)
sim.path_status = ones(1, 5);
row = evaluate_performance(t, 1, sim);
assert(isnan(row.false_alarm_rate))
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
