function [active, active_ids, relative_energy] = detect_paths(A, B, C, D, threshold)
% 输入四个完整因子和相对功率门限，返回掩码、RIS 编号和相对能量。
% 指定第一维，单行因子也逐个候选列求范数。
assert(isscalar(threshold) && threshold > 0 && threshold < 1)
norms = [vecnorm(A, 2, 1); vecnorm(B, 2, 1); vecnorm(C, 2, 1); vecnorm(D, 2, 1)];
assert(all(isfinite(norms(:))))
live = all(norms > 0, 1);
relative_energy = zeros(1, size(norms, 2));
if any(live)
    % 二进制对数拆分保留尾数，避免能量连乘下溢及 log/exp 往返的边界误差。
    [fraction, exponent] = log2(norms(:, live));
    power = sum(exponent, 1);
    amplitude = pow2(prod(fraction, 1), power - max(power));
    relative_energy(live) = (amplitude / max(amplitude)).^2;
end
active = relative_energy > threshold;
active_ids = find(active);
end
