function [p, exitflag] = position_wnls(params, initial, J, cfg)
% 根据检出参数、公共初值及米制联合 FIM求位置(m)，返回求解器退出标志。
ids = params.active_ids;
ris = cfg.ris_positions(:, ids);
offset = cfg.bs_position - ris;
first = vecnorm(offset);
scale = 2 * pi * cfg.spacing / cfg.wavelength;
distance = cfg.c * params.tau(ids) - first;
phase = [params.phi_u(ids); params.phi_x(ids); params.phi_z(ids)];
phase(2:3, :) = phase(2:3, :) - scale * offset([1 3], :) ./ first;

%% 半正定权重按谱分解开方，去掉浮点舍入产生的负零
[V, eigenvalues] = eig(J, 'vector');
W = diag(sqrt(max(eigenvalues, 0) / max(eigenvalues))) * V.';
options = optimoptions('lsqnonlin', 'Display', 'off', ...
    'OptimalityTolerance', 1e-10, 'FunctionTolerance', 1e-12, 'StepTolerance', 1e-10);
[p, ~, ~, exitflag] = lsqnonlin(@residual, initial, [], [], options);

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
