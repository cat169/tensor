function [p, points] = position_geometry(params, cfg)
% 输入 MUSIC 全长字段，输出平均位置和各检出路径的位置列（米）。
ids = params.active_ids;
ris = cfg.ris_positions(:, ids);
offset = cfg.bs_position - ris;
first = vecnorm(offset);
scale = 2 * pi * cfg.spacing / cfg.wavelength;

%% 扣除 RIS 指向基站的已知相位，UE 的 y 方向取反
direction = [params.phi_x(ids); -params.phi_u(ids); params.phi_z(ids)] / scale;
direction([1 3], :) = direction([1 3], :) - offset([1 3], :) ./ first;
distance = cfg.c * params.tau(ids) - first;
points = ris + direction ./ vecnorm(direction) .* distance;
p = mean(points, 2);
end

