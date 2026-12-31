function [phase, info, objective] = estimate_ris_phase(y, Omega, l, cfg)
% 输入第 l 条路径的配置因子、NR × G 权重及已知几何。
% 返回 x、z 两个未折叠复合相位及按粗峰高低排列的多起点诊断。
q = 2 * pi * cfg.spacing / cfg.wavelength;
offset = cfg.bs_position - cfg.ris_positions(:, l);
mu = q * offset([1 3]) / norm(offset);
phase = nan(2, 1);
% 第三输出仅供独立差分核验，返回 SQP 实际使用的目标函数。
objective = [];
info.mu = mu;
info.coarse = nan(2, cfg.music_peaks);
info.refined = info.coarse;
info.coarse_score = nan(1, cfg.music_peaks);
info.score = info.coarse_score;
info.exitflag = info.score;
info.winner = NaN;
info.uv = phase;
if norm(y) == 0
    return
end
y = y / norm(y);

%% x 下标变化最快。普通转置构造配置响应，共轭转置计算相关性。
[ix, iz] = ndgrid(0:cfg.Nx-1, 0:cfg.Nz-1);
indices = [ix(:) iz(:)];
W = Omega.' .* exp(1i * indices * mu).';
slope = 1i * q * indices;
[points, scores] = coarse_peaks(W, slope, y, cfg.music_disk_step, cfg.music_peaks);
if isempty(scores)
    return
end

%% 解析梯度精化。保留每个起点，优化器未改善或不可行时不损失粗峰。
opts = optimoptions('fmincon', 'Algorithm', 'sqp', 'Display', 'off', ...
    'SpecifyObjectiveGradient', true, 'OptimalityTolerance', 1e-10, ...
    'StepTolerance', 1e-12, 'ConstraintTolerance', 1e-12);
objective = @(u) projection_loss(u, W, slope, y);
for k = 1:numel(scores)
    start = points(:, k);
    [u, ~, flag] = fmincon(objective, start, [], [], [], [], ...
        [-1; -1], [1; 1], @disk, opts);
    info.exitflag(k) = flag;
    info.coarse(:, k) = start;
    info.coarse_score(k) = scores(k);
    if ~all(isfinite(u)) || norm(u) > 1 + 1e-8
        u = start;
    end
    u = u / max(1, norm(u));
    if objective(start) <= objective(u)
        u = start;
    end
    info.refined(:, k) = u;
    info.score(k) = 1 - objective(u);
end
[~, info.winner] = max(info.score(1:numel(scores)));
info.uv = info.refined(:, info.winner);
phase = mu + q * info.uv;
end

function [points, scores] = coarse_peaks(W, slope, y, step, limit)
% 圆盘内八邻域峰与圆周峰合并，再检查邻近的内部和边界采样点。
n = ceil(2 / step);
axis_grid = linspace(-1, 1, n + 1);
[x, z] = ndgrid(axis_grid, axis_grid);
inside = x.^2 + z.^2 <= 1;
count = 4 * ceil(pi / (2 * step));
theta = (0:count-1) * (2 * pi / count);
circle = [cos(theta); sin(theta)];
circle = circle ./ max(1, vecnorm(circle, 2, 1));
all_points = [[x(inside).'; z(inside).'] circle];
H = W * exp(slope * all_points);
power = sum(abs(H).^2, 1);
all_scores = -inf(size(power));
ok = power > 0;
all_scores(ok) = abs(y' * H(:, ok)).^2 ./ power(ok);
grid = -inf(size(x));
grid(inside) = all_scores(1:nnz(inside));
padded = -inf(n + 3);
padded(2:end-1, 2:end-1) = grid;
peak = isfinite(grid);
for i = 0:2
    for j = 0:2
        peak = peak & grid >= padded((1:n+1) + i, (1:n+1) + j);
    end
end
rim = all_scores(nnz(inside)+1:end);
rim_peak = isfinite(rim) & rim >= circshift(rim, 1) & rim >= circshift(rim, -1);
candidates = find([reshape(peak(inside), 1, []) rim_peak]);
[~, order] = sort(all_scores(candidates), 'descend');
points = zeros(2, 0);
scores = zeros(1, 0);
for j = reshape(order, 1, [])
    k = candidates(j);
    u = all_points(:, k);
    near = sum((all_points - u).^2, 1) <= (1.01 * step)^2;
    if any(all_scores(near) > all_scores(k)) || any(vecnorm(points - u, 2, 1) <= 2 * step)
        continue
    end
    points(:, end + 1) = u;
    scores(end + 1) = all_scores(k);
    if numel(scores) == limit
        break
    end
end
end

function [loss, gradient] = projection_loss(u, W, slope, y)
% 消去复尺度后的投影残差。y 已归一化，残差与 h 正交。
a = exp(slope * u);
h = W * a;
power = real(h' * h);
if power == 0
    loss = 1;
    gradient = zeros(2, 1);
    return
end
alpha = (h' * y) / power;
residual = y - alpha * h;
loss = real(residual' * residual);
if nargout > 1
    J = W * (a .* slope);
    gradient = -2 * real((alpha * J)' * residual);
end
end

function [c, ceq] = disk(u)
c = u' * u - 1;
ceq = [];
end
