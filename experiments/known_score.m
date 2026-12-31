function [v, mapping, err, optimal] = known_score(F, h, ids, B, truth, fixed)
% 以完整估计重构，物理编号匹配与四维真值最优匹配分开评价。
X = h * (F{1} * khatri_rao(F{4}, F{3}, F{2}).');
v = norm(X(:) - truth.channel(:))^2 / norm(truth.channel(:))^2;
if fixed
    mapping = zeros(size(B, 2), 1);
    mapping(ids) = 1:numel(ids);
else
    mapping = known_assignment(similarity(B, F{2}));
end

%% 真实路径仅在这里进入离线评分，误差列依次对应 A、C、D
T = {truth.A, truth.B, truth.C, truth.D};
for f = 1:4
    xi(:, :, f) = similarity(T{f}, F{f});
end
err = errors_at(xi, mapping(truth.path_ids));
optimal = nan(size(err));
if ~fixed
    optimal = errors_at(xi, known_assignment(prod(xi, 3)));
end
end

function x = similarity(T, M)
% 方向余弦，零向量相似度定义为零。
d = vecnorm(T).' * vecnorm(M);
x = abs(T' * M);
x(d > 0) = x(d > 0) ./ d(d > 0);
end

function e = errors_at(xi, col)
% 未分配的真路径按 1 惩罚。
e = ones(numel(col), 3);
for j = 1:numel(col)
    if col(j) > 0
        e(j, :) = 1 - reshape(xi(j, col(j), [1 3 4]), 1, 3).^2;
    end
end
end
