function [row, J, points] = joint_fit(params, Omega, cfg, Y, mode, keep, target)
% 单组定位及离线评价。仅 B、C 传入 Oracle 交集，target 仅在求解结束后使用。
timer = tic;
if mode == 'B'
    params.active_ids = keep;
    S = channel_response(params, Omega, cfg);
    params.rho(keep) = (S \ Y(:)).';
end
ids = params.active_ids;
ris = cfg.ris_positions(:, ids);
offset = cfg.bs_position - ris;
first = vecnorm(offset);
scale = 2 * pi * cfg.spacing / cfg.wavelength;
distance = cfg.c * params.tau(ids) - first;
phase = [params.phi_u(ids); params.phi_x(ids); params.phi_z(ids)];
phase(2:3, :) = phase(2:3, :) - scale * offset([1 3], :) ./ first;

%% 几何初值和固定联合信息权重
direction = [phase(2, :); -phase(1, :); phase(3, :)] / scale;
points = ris + direction ./ vecnorm(direction) .* distance;
initial = mean(points, 2);
if mode == 'C'
    initial = mean(points(:, ismember(ids, keep)), 2);
elseif mode == 'D' || mode == 'F'
    S = channel_response(params, Omega, cfg);
    weights = abs(params.rho(ids)).^2 .* vecnorm(S).^2;
    initial = sum(points .* weights, 2) / sum(weights);
end
before = initial;
limit = min(cfg.ris_positions(2, :));
upper = [];
if mode == 'E' || mode == 'F'
    upper = [Inf; limit; Inf];
    initial(2) = min(initial(2), limit);
end
J = channel_fim(params, Omega, cfg);

%% 半正定权重按谱分解开方，去掉浮点舍入产生的负零
[V, eigenvalues] = eig(J, 'vector');
W = diag(sqrt(max(eigenvalues, 0) / max(eigenvalues))) * V.';
options = optimoptions('lsqnonlin', 'Display', 'off', ...
    'OptimalityTolerance', 1e-10, 'FunctionTolerance', 1e-12, 'StepTolerance', 1e-10);
[p, cost, ~, exitflag, info] = lsqnonlin(@residual, initial, [], upper, options);
ms = 1000 * toc(timer);
delta = p - target;
% 记录末点跨越相位主值区间的残差数，另存相对真值位置的分支变化。
cycles = @(x) round((phase - scale * [-1; 1; 1] .* ...
    (x([2 1 3]) - ris([2 1 3], :)) ./ vecnorm(x - ris)) / (2 * pi));
row = [before; initial; p; delta; norm(initial - target); norm(delta); ...
    norm(residual(initial))^2; cost; norm(residual(target))^2; exitflag; ...
    info.iterations; info.funcCount; p(2) > limit; ms; nnz(cycles(p)); ...
    nnz(cycles(p) ~= cycles(target))].';

    function e = residual(point)
        % 各列为一条路径，空间相位差按周期折返。
        delta = point - ris;
        r = vecnorm(delta);
        model = scale * [-delta(2, :); delta(1, :); delta(3, :)] ./ r;
        angular = angle(exp(1i * (phase - model)));
        errors = [distance - r; angular];
        e = W * errors(:);
    end
end
