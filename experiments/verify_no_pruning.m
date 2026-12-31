function row = verify_no_pruning(old, S, h, info, replay)
% 比对历史快照与无剪枝结果，输出共同轮数及各项最大绝对误差。
assert(all(h.rank == 5) && isequal(h.column_ids, 1:5) && all(cellfun(@isempty, h.deleted_ids)))
assert(all(cellfun(@(x) size(x, 2) == 5 && all(isfinite(x(:))), S(:))))
assert(all(isfinite(h.shared_precision(:))) && all(isfinite(h.noise_precision)))
[~, ~, ~, init] = init_known_B_ls(old.Y / old.h.scale, old.S{1, 2});
n = min([find(~cellfun(@isempty, old.h.deleted_ids)); 101]) - 1;
ix = 1:n;
delta = @(x, y) max(abs(x(:) - y(:)));
row = [n delta(replay, old.Y) abs(h.scale - old.h.scale) ...
    delta(info.components, init.components) max(cellfun(delta, info.factors, init.factors)) ...
    max(cellfun(delta, S(ix, :), old.S(ix, :)), [], 'all') ...
    delta(h.shared_precision(ix, :), old.h.shared_precision(ix, :)) ...
    delta(h.noise_precision(ix), old.h.noise_precision(ix)) delta(h.rank(ix), old.h.rank(ix))];
assert(all(row(2:end) == 0))
end
