function [active, active_ids, relative_energy] = detect_paths(A, B, C, D, threshold)
% 输入四个完整因子和相对功率门限，返回掩码、RIS 编号和相对能量。
% 先减最大对数能量再取指数，避免将四个极小范数直接相乘。
assert(isscalar(threshold) && threshold > 0 && threshold < 1)
norms = [vecnorm(A); vecnorm(B); vecnorm(C); vecnorm(D)];
assert(all(isfinite(norms(:))))
log_energy = 2 * sum(log(norms), 1);
relative_energy = zeros(size(log_energy));
if any(isfinite(log_energy))
    relative_energy = exp(log_energy - max(log_energy));
end
active = relative_energy > threshold;
active_ids = find(active);
end
