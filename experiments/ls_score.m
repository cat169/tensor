function [sample, paths, pair] = ls_score(b, F, H, B, fixed)
% 离线评分。按物理编号记录方向误差、分量能量及 1/5 两列相关性。
T = b.truth;
active = logical(b.cfg.path_status(2:end));
[v, map, e] = known_score(F, H.scale, H.column_ids, B, T, fixed);
detected = map.' > 0;
exact = isequal(active, detected) && nnz(detected) == H.rank(end);
X = H.scale * (F{1} * khatri_rao(F{4}, F{3}, F{2}).');
residual = norm(b.Y(:) - X(:));
gamma = H.noise_precision(end);
deletion = nan(1, b.cfg.L);
for i = 1:b.cfg.max_iter
    deletion(H.deleted_ids{i}) = i;
end
paths = nan(b.cfg.L, 11);
pair = nan(2, 6);
for l = 1:b.cfg.L
    x = zeros(numel(b.Y), 1);
    j = map(l);
    paths(l, 1:3) = [l active(l) detected(l)];
    if j > 0
        x = H.scale * kron(F{4}(:, j), kron(F{3}(:, j), kron(F{2}(:, j), F{1}(:, j))));
        paths(l, 4) = H.column_ids(j);
    end
    if fixed
        paths(l, 5) = deletion(l);
    end
    if active(l)
        p = find(T.path_ids == l);
        y = kron(T.D(:, p), kron(T.C(:, p), kron(T.B(:, p), T.A(:, p))));
        paths(l, 6:8) = e(p, :);
        paths(l, 9) = norm(y - x)^2 / norm(y)^2;
    else
        paths(l, 10) = norm(x)^2;
    end
    paths(l, 11) = norm(x)^2;
end

%% 每个估计列分别与自己的方向、对方的方向比较
swap = false;
mixed = false;
if all(active([1 5]) & detected([1 5]))
    reference = {T.A, T.C, T.D};
    estimate = F([1 3 4]);
    for l = 1:2
        id = 1 + 4 * (l - 1);
        for f = 1:3
            y = estimate{f}(:, map(id));
            Z = reference{f}(:, [1 end]);
            d = vecnorm(Z) * norm(y);
            z = abs(y' * Z);
            z(d > 0) = z(d > 0) ./ d(d > 0);
            pair(l, f) = z(l);
            pair(l, f + 3) = z(3 - l);
        end
    end
    diff = pair(:, 4:6) - pair(:, 1:3);
    swap = all(diff > 0, 'all');
    mixed = ~swap && ~all(diff < 0, 'all');
end
% 诊断标签不参与推断。重构误差超过原观测噪声也列为其他异常。
other = ~swap && (mixed || ~exact || norm(T.channel(:) - X(:)) > norm(b.Y(:) - T.channel(:)));
sample = [v 10 * log10(v) H.rank(end) nnz(active) exact swap mixed other mean(e, 1) ...
    gamma gamma * T.noise_variance residual residual / norm(b.Y(:)) ...
    nnz(detected & ~active) nnz(~detected & active) detected deletion];
end
