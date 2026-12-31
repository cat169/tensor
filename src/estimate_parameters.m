function [params, info] = estimate_parameters(M_A, M_C, M_D, Omega, active_ids, cfg)
% 输入完整因子、各 RIS 配置、有效物理编号和已知系统参数。
% 输出按原始 RIS 编号排列。相位用 rad，时延用 s，未估项为 NaN。
ids = reshape(active_ids, 1, []);
blank = nan(1, cfg.L);
params.active_ids = ids;
params.phi_u = blank;
params.tau = blank;
params.phi_x = blank;
params.phi_z = blank;
params.valid = false(1, cfg.L);
info.ue = cell(1, cfg.L);
info.delay = cell(1, cfg.L);
info.ris = cell(1, cfg.L);
period_ns = 1e9 / cfg.delta_f;
for l = ids
    % 每条路径独立搜索，UE 相位周期延拓，时延只在允许区间内精化。
    [params.phi_u(l), info.ue{l}] = search_one(M_A(:, l), 1, -pi, pi, ...
        cfg.music_phase_step, cfg.music_phase_tol, true);
    lower_ns = 1e9 * norm(cfg.bs_position - cfg.ris_positions(:, l)) / cfg.c;
    [delay_ns, info.delay{l}] = search_one(M_D(:, l), -2 * pi / period_ns, ...
        lower_ns, period_ns, cfg.music_delay_step_ns, cfg.music_delay_tol_ns, false);
    params.tau(l) = delay_ns * 1e-9;
    [phase, info.ris{l}] = estimate_ris_phase(M_C(:, l), Omega(:, :, l), l, cfg);
    params.phi_x(l) = phase(1);
    params.phi_z(l) = phase(2);
    params.valid(l) = all(isfinite([phase(:); params.phi_u(l); params.tau(l)]));
end
end

function [value, diag] = search_one(y, slope, lo, hi, step, tol, periodic)
% 在半开区间取粗网格。以粗峰为原点精化，避免绝对时延影响停止容差。
value = NaN;
diag = struct('coarse', NaN, 'score', NaN, 'exitflag', NaN);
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
[offset, ~, flag] = fminbnd(@(t) -score(center + t), left, right, ...
    optimset('TolX', tol, 'Display', 'off'));
points = center + [0 left offset right];
if periodic
    points = mod(points + pi, 2 * pi) - pi;
else
    points = min(max(points, lo), hi - eps(hi));
end
[peak, best] = max(score(points));
value = points(best);
diag.coarse = center;
diag.score = peak;
diag.exitflag = flag;
end
