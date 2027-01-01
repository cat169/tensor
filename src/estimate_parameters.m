function est = estimate_parameters(Y, M_A, M_C, M_D, active, Omega, noise_var, cfg)
% 在检出列提取相位和秒制时延，使用原始物理观测联合估计增益。
ids = find(active);
est.active = active;
est.noise_var = noise_var;
est.rho = nan(1, cfg.L);
blank = nan(1, cfg.L);
est.active_ids = ids;
est.phi_u = blank;
est.tau = blank;
est.phi_x = blank;
est.phi_z = blank;
est.valid = false(1, cfg.L);
period_ns = 1e9 / cfg.delta_f;
for l = ids
    % 每条路径独立搜索，UE 相位周期延拓，时延只在允许区间内精化。
    est.phi_u(l) = search_one(M_A(:, l), 1, -pi, pi, ...
        cfg.music_phase_step, cfg.music_phase_tol, true);
    lower_ns = 1e9 * norm(cfg.bs_position - cfg.ris_positions(:, l)) / cfg.c;
    delay_ns = search_one(M_D(:, l), -2 * pi / period_ns, ...
        lower_ns, period_ns, cfg.music_delay_step_ns, cfg.music_delay_tol_ns, false);
    est.tau(l) = delay_ns * 1e-9;
    phase = estimate_ris_phase(M_C(:, l), Omega(:, :, l), l, cfg);
    est.phi_x(l) = phase(1);
    est.phi_z(l) = phase(2);
    est.valid(l) = all(isfinite([phase(:); est.phi_u(l); est.tau(l)]));
end

%% 因子存在尺度模糊，直接在物理观测上求复增益
if ~isempty(ids) && all(est.valid(ids))
    S = channel_response(est, Omega, cfg);
    est.rho(ids) = (S \ Y(:)).';
end
end

function value = search_one(y, slope, lo, hi, step, tol, periodic)
% 在半开区间取粗网格。以粗峰为原点精化，避免绝对时延影响停止容差。
value = NaN;
if norm(y) == 0 || lo >= hi
    return
end
y = y / norm(y);
n = (0:numel(y)-1).';
count = ceil((hi - lo) / step);
dx = (hi - lo) / count;
grid = lo + (0:count-1) * dx;
if ~periodic
    grid = [grid hi - eps(hi)];
end
score = @(x) abs(y' * exp(1i * slope * n * x)).^2 / numel(y);
[~, best] = max(score(grid));
center = grid(best);
left = -dx;
right = dx;
if ~periodic
    left = max(left, lo - center);
    right = min(right, hi - eps(hi) - center);
end
offset = fminbnd(@(t) -score(center + t), left, right, ...
    optimset('TolX', tol, 'Display', 'off'));
points = center + [0 left offset right];
if periodic
    points = mod(points + pi, 2 * pi) - pi;
else
    points = min(max(points, lo), hi - eps(hi));
end
[~, best] = max(score(points));
value = points(best);
end
