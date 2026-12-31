function [m, paths, columns] = evaluate_path_detection(F, ids, scale, B, truth, group)
% 离线评价末轮因子。ids 是保留的原始列编号，B 为完整几何字典。
% 输出样本指标、逐 RIS 明细和逐保留列诊断。A 的零列不强行指派身份。
[A, V, C, D] = F{:};
L = size(B, 2);
energy = (scale * vecnorm(A) .* vecnorm(V) .* vecnorm(C) .* vecnorm(D)).^2;
live = energy > 0;
assert(all(isfinite(energy)))
labels = ids;
if group == "A"
    labels = zeros(size(ids));
    if any(live)
        % 仅对可辨识列做最大总相关性匹配，五列穷举至多 120 种。
        score = abs((B ./ vecnorm(B))' * (V(:, live) ./ vecnorm(V(:, live))));
        P = perms(1:L);
        P = P(:, 1:nnz(live));
        idx = sub2ind(size(score), P, repmat(1:nnz(live), size(P, 1), 1));
        [~, best] = max(sum(score(idx), 2));
        labels(live) = P(best, :);
    end
end
columns = table(ids(:), labels(:), energy(:), 'VariableNames', {'column_id','ris_id','energy'});
actual = ismember(1:L, truth.path_ids);
hard = double(ismember(1:L, labels));
if group == "A" && any(~live)
    hard(hard == 0) = NaN;
end
pred = ismember(1:L, labels(live));
m.retained_rank = numel(ids);
m.effective_rank = nnz(live);
m.zero_columns = nnz(~live);
m.rank_correct = numel(ids) == nnz(actual);
m.effective_rank_correct = nnz(live) == nnz(actual);
m.hard_exact = double(isequal(hard, double(actual)));
if any(isnan(hard))
    m.hard_exact = NaN;
end
m.exact = isequal(pred, actual);
m.tp = nnz(pred & actual);
m.fp = nnz(pred & ~actual);
m.fn = nnz(~pred & actual);
m.tn = nnz(~pred & ~actual);

%% 漏检的方向误差记 1，条件误差仅对实际检出的真路径统计
err = nan(L, 3);
snr = nan(L, 1);
nmse = nan(L, 1);
for j = 1:numel(truth.path_ids)
    l = truth.path_ids(j);
    h = kron(kron(truth.D(:, j), truth.C(:, j)), kron(truth.B(:, j), truth.A(:, j)));
    snr(l) = 10 * log10(norm(h)^2 / (numel(h) * truth.noise_variance));
    nmse(l) = 1;
    if pred(l)
        k = find(labels == l);
        x = scale * kron(kron(D(:, k), C(:, k)), kron(V(:, k), A(:, k)));
        nmse(l) = norm(x - h)^2 / norm(h)^2;
        err(l, 1) = direction_error(truth.A(:, j), A(:, k));
        err(l, 2) = direction_error(truth.C(:, j), C(:, k));
        err(l, 3) = direction_error(truth.D(:, j), D(:, k));
    end
end
penalty = err;
penalty(actual & ~pred, :) = 1;
paths = table((1:L).', actual.', hard.', pred.', snr, nmse, ...
    'VariableNames', {'ris_id','actual','hard','effective','path_snr_db','path_nmse'});
paths = [paths array2table([err penalty], 'VariableNames', ...
    {'err_A','err_C','err_D','penalty_A','penalty_C','penalty_D'})];
end

function e = direction_error(x, y)
e = 1 - abs((x / norm(x))' * (y / norm(y)))^2;
end
