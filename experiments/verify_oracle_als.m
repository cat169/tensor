function verify_oracle_als()
% 从项目根目录执行，不写结果。核对 Oracle、稀疏编号、身份匹配和零列。
addpath('src')
previous = rng;
restore_rng = onCleanup(@() rng(previous));
cfg = config();
rng(cfg.random_seed, 'twister')
cfg.path_status = [0 1 1 1 1 1];
[Y, ~, truth] = generate_signal(cfg);
B = truth.B;
[S, h] = oracle_als(Y, B, 1:5, 5);
Yn = Y / h.scale;
[~, ~, ~, info] = init_known_B_ls(Yn, B);
ref = als_joint_known_B(Yn, info, 5);
for k = 1:numel(S)
    assert(norm(S{k} - ref{k}, 'fro') < 1e-10 * max(1, norm(ref{k}, 'fro')))
end

%% 非连续编号，检验先选列再解混和物理尺度恢复
cfg.path_status = [0 1 0 0 0 1];
[Y, ~, truth] = generate_signal(cfg);
ids = [1 5];
[S, h] = oracle_als(truth.channel, B, ids, 3);
assert(isequal(h.column_ids, ids))
assert(isequal(S{1, 2}, B(:, ids)))
[m, p] = evaluate_path_detection(S(end, :), ids, h.scale, B, truth, "B");
assert(m.exact && max(p.path_nmse(ids)) < 1e-16)
F = {truth.A, truth.B, truth.C, truth.D};
for j = 1:4
    F{j} = F{j}(:, [2 1]);
end
[m, ~, c] = evaluate_path_detection(F, [2 4], 1, B, truth, "A");
assert(m.exact && isequal(c.ris_id, [5; 1]))
F{1}(:, 1) = 0;
[m, p, c] = evaluate_path_detection(F, [2 4], 1, B, truth, "A");
assert(m.rank_correct && ~m.exact && isnan(m.hard_exact))
assert(m.fn == 1 && c.ris_id(1) == 0 && p.penalty_A(5) == 1)
[m, p] = evaluate_path_detection(F, [5 1], 1, B, truth, "C");
assert(m.hard_exact == 1 && ~m.exact && p.effective(5) == 0)
F{1}(:, 1) = truth.A(:, 2);
F{2}(:, 1) = B(:, 2);
m = evaluate_path_detection(F, [2 1], 1, B, truth, "C");
assert(m.rank_correct && ~m.exact && m.fp == 1 && m.fn == 1)
disp('Oracle ALS 与路径评价自检通过')
end
