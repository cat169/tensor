function results = audit_proposed(results, out)
% 输入 verify_proposed 的表和 main(1) 目录，核对历史 MAT 与正式接口，输出 CSV。
addpath('src')
previous = rng;
restore = onCleanup(@() rng(previous));
base = 'results/ard_20270101_005205_550';
load(fullfile(base, 'settings.mat'), 'T', 'scenarios')
load(fullfile(base, 'decisions.mat'), 'samples', 'paths')
cfg = config();
fit = rmfield(cfg, {'ue_position','path_status','snr_db'});
results.nmse_db = 10 * log10(results.nmse);
results.active = strings(height(results), 1);
results.ids = results.active;
data = zeros(height(results), 9);
delta = @(x, y) max(abs(x(:) - y(:)));
for k = 1:height(results)
    s = results.scenario(k);
    n = results.snr_db(k);
    j = find(T.scenario == s & T.snr_db == n & T.seed == cfg.random_seed);
    old = load(fullfile(base, sprintf('trial_%03d.mat', j)));
    load(fullfile(base, sprintf('energy_%03d_B.mat', j)), 'z')
    cfg.path_status = [0 scenarios(s, :)];
    cfg.snr_db = n;
    rng(cfg.random_seed, 'twister')
    [Y, Omega, truth] = generate_signal(cfg);
    assert(isequal(old.Y, Y) && isequal(old.Omega, Omega))
    [A, B, C, D, h, S, info] = vbcp_proposed(old.Y, fit);
    assert(isequal(S, old.S) && isequal(S(end, :), {A B C D}))
    assert(all(cellfun(@(x) size(x, 2) == 5, S(:))))
    assert(isequal(h.column_ids, 1:5) && isequal(h.active_ids, truth.path_ids))
    assert(h.estimated_rank == results.rank(k))
    row = samples.scenario == s & samples.snr_db == n & samples.trial == 1 & samples.group == "B";
    cols = paths.scenario == s & paths.snr_db == n & paths.trial == 1 & paths.group == "B";
    assert(isequal(h.active, logical(paths.effective(cols).')))
    assert(isequal(h.active, z.eta(end, :) > cfg.energy_threshold))
    results.active(k) = "R" + sprintf('%d', h.active);
    results.ids(k) = join(string(h.active_ids), " ");
    data(k, :) = [j delta(Y, old.Y) delta(info.components, old.info.components) ...
        max(cellfun(delta, info.factors, old.info.factors)) max(cellfun(delta, S, old.S), [], 'all') ...
        delta(h.shared_precision, old.h.shared_precision) delta(h.noise_precision, old.h.noise_precision) ...
        delta(h.relative_energy, z.eta(end, :)) abs(results.nmse(k) - samples.nmse(row))];
    assert(h.scale == old.h.scale && all(data(k, 2:7) == 0))
    % 历史重构将尺度先乘入 A，正式版在矩阵乘法后恢复尺度。
    X = h.scale * A * khatri_rao(D, C, B).';
    err = norm(X(:) - truth.channel(:))^2 / norm(truth.channel(:))^2;
    assert(err == samples.nmse(row))
    I = h.active_ids;
    X = h.scale * (A(:, I) * khatri_rao(D(:, I), C(:, I), B(:, I)).');
    err = norm(X(:) - truth.channel(:))^2 / norm(truth.channel(:))^2;
    assert(err == results.nmse(k))
    if s == 1 && n == 30
        r = load(fullfile(out, 'trial_001.mat'));
        assert(isequal(r.Y, Y) && isequal(r.Omega, Omega) && isequal(r.history, h))
        assert(isequal({r.M_A r.B r.M_C r.M_D}, S(end, :)))
        assert(isequal(r.ris_detected, h.active) && isequal(r.active_ids, I))
        assert(r.estimated_rank == h.estimated_rank && r.nmse == err)
        assert(isequal(size(r.B), [8 5]) && isequal(size(r.Omega), [25 8 5]))
        assert(isequal(size(h.shared_precision), [100 5]) && isequal(size(h.noise_precision), [100 1]))
    end
    for l = h.active_ids
        assert(isequal(size(A(:, l)), [8 1]) && isequal(size(C(:, l)), [8 1]))
        assert(isequal(size(D(:, l)), [30 1]) && isequal(size(Omega(:, :, l)), [25 8]))
    end
end
names = {'archive_index','Y_diff','ls_diff','init_diff','snapshot_diff','shared_diff','noise_diff','energy_diff','nmse_diff'};
results = [results array2table(data, 'VariableNames', names)];
writetable(results, fullfile(out, 'verification.csv'))
end
