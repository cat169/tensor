function [snapshots, history] = oracle_als(Y, B, ids, max_iter)
% 已知有效 RIS 编号的联合 ALS。输入物理观测、完整几何字典、编号和轮数。
% 返回归一化因子快照、物理尺度及各列对应的原始 RIS 编号。
history.scale = norm(Y(:)) / sqrt(numel(Y));
history.column_ids = ids;
Yn = Y / history.scale;
[~, ~, ~, info] = init_known_B_ls(Yn, B(:, ids));
snapshots = als_joint_known_B(Yn, info, max_iter);
end
