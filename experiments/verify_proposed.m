function results = verify_proposed()
% 在仓库根目录执行，返回五场景三档 SNR 的配对回归表，不写历史结果。
old_path = path;
restore_path = onCleanup(@() path(old_path));
old_rng = rng;
restore_rng = onCleanup(@() rng(old_rng));
addpath('src')
cfg = config();
assert(cfg.max_iter == 100 && ~cfg.prune_enable)
check_detector(cfg.energy_threshold)
scenarios = [1 1 1 1 1; 0 1 1 1 1; 1 1 1 1 0; 1 0 0 0 1; 0 1 1 1 0];
rows = zeros(15, 5);
k = 0;
for scenario = 1:5
    cfg.path_status = [0 scenarios(scenario, :)];
    for snr_db = [-10 10 30]
        cfg.snr_db = snr_db;
        rng(cfg.random_seed, 'twister')
        [Y, ~, truth] = generate_signal(cfg);
        fit = rmfield(cfg, {'ue_position','path_status','snr_db'});
        [a, b, c, d, old, ref, init] = vbcp_known_B(Y, fit, @init_known_B_ls);
        % 正式实现完全不依赖历史剪枝参数。
        fit = rmfield(fit, {'prune_enable','prune_start','prune_threshold','prune_patience','initial_rank'});
        [A, B, C, D, h, S, info] = vbcp_proposed(Y, fit);
        assert(isequal(init.factors, info.factors) && isequal(init.components, info.components))
        assert(isequal(ref, S) && isequal(old.scale, h.scale))
        assert(isequal(old.shared_precision, h.shared_precision))
        assert(isequal(old.noise_precision, h.noise_precision))
        assert(all(isfinite(h.shared_precision(:))) && all(isfinite(h.noise_precision)))
        assert(isequal(h.column_ids, 1:cfg.L))
        e = (vecnorm(a) .* vecnorm(b) .* vecnorm(c) .* vecnorm(d)).^2;
        assert(isequal(h.active, e > cfg.energy_threshold * max(e)))
        assert(isequal(h.active_ids, truth.path_ids))
        assert(h.estimated_rank == numel(truth.path_ids))
        X0 = old.scale * a * khatri_rao(d, c, b).';
        I = h.active_ids;
        X = h.scale * (A(:, I) * khatri_rao(D(:, I), C(:, I), B(:, I)).');
        err = norm(X - X0, 'fro') / norm(truth.channel(:));
        assert(err < 1e-10)
        nmse = norm(X(:) - truth.channel(:))^2 / norm(truth.channel(:))^2;
        k = k + 1;
        rows(k, :) = [scenario snr_db h.estimated_rank err nmse];
    end
end
results = array2table(rows, 'VariableNames', {'scenario','snr_db','rank','relative_change','nmse'});
disp(results)
end

function check_detector(epsilon)
% 零列、空集合、非连续标签和直接连乘下溢。
U = ones(1, 5);
[mask, ids, eta] = detect_paths(zeros(1, 5), U, U, U, epsilon);
assert(~any(mask) && isempty(ids) && all(eta == 0))
A = [1 0 1e-5 0 0.5];
[~, ids, eta] = detect_paths(A, U, U, U, epsilon);
assert(isequal(ids, [1 5]))
[~, ids, tiny] = detect_paths(A * 1e-100, U, U * 1e-100, U * 1e-100, epsilon);
assert(isequal(ids, [1 5]) && max(abs(tiny - eta)) < 1e-12)
end
