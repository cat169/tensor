function [peb, C, H] = position_peb(J, ids, p, cfg)
% 输入米制理论信息矩阵、真实编号与位置，输出 PEB(m)、位置 CRB(m²) 和雅可比。
scale = 2 * pi * cfg.spacing / cfg.wavelength;
H = zeros(4 * numel(ids), 3);
for i = 1:numel(ids)
    offset = p - cfg.ris_positions(:, ids(i));
    distance = norm(offset);
    u = offset / distance;
    T = scale * (eye(3) - u * u.') / distance;
    H(4 * (i - 1) + (1:4), :) = [u.'; -T(2, :); T(1, :); T(3, :)];
end

%% 秩不足时不存在有限的三维联合下界
information = H.' * J * H;
if rank(information) < 3
    C = nan(3);
    peb = Inf;
    return
end
C = information \ eye(3);
peb = sqrt(trace(C));
end

