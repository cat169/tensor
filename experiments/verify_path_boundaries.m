function verify_path_boundaries()
% 在仓库根目录运行，核验七类末轮判决及极小尺度下的编号。
addpath('src')
cfg = config();
tol = cfg.energy_threshold;
u = ones(1, 5);
[mask, ids, eta] = detect_paths(u, u, u, u, tol);
assert(all(mask) && isequal(ids, 1:5) && isequal(eta, u))
a = [1 0 0.5 0 0.25];
[mask, ids, eta] = detect_paths(a, u, u, u, tol);
assert(isequal(mask, a > 0) && isequal(ids, [1 3 5]) && isequal(eta, a.^2))
z = zeros(1, 5);
[mask, ids, energy] = detect_paths(z, z, z, z, tol);
assert(~any(mask) && isempty(ids) && isequal(energy, z))
tiny = 1e-200;
[~, ids, energy] = detect_paths(a * tiny, u * tiny, u * tiny, u * tiny, tol);
assert(isequal(ids, [1 3 5]) && isequal(energy, eta))
% 幅值取门限平方根及两侧相邻双精度数，等号必须拒绝。
r = sqrt(tol);
x = [1, r - eps(r), r, r + eps(r), 0];
[mask, ids, energy] = detect_paths(x, u, u, u, tol);
assert(energy(3) == tol && isequal(mask, x.^2 > tol) && isequal(ids, [1 4]))
v = [2i -4 0.5i 8 -2i];
w = [-1i 2 4i -0.5 2];
[~, ids, energy] = detect_paths(x .* v, u, w, u ./ (v .* w), tol);
assert(isequal(ids, [1 4]) && isequal(energy, x.^2))
disp('Detector checks passed')
end
