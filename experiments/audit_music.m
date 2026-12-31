function audit_music(out)
% 输入 MUSIC 结果目录，核验候选、物理误差和因子方向误差，输出诊断表。
load(fullfile(out, 'settings.mat'), 'T', 'base', 'cfg')
source = load(fullfile(base, 'settings.mat'), 'base');
R = readtable(fullfile(out, 'paths.csv'));
P = readtable(fullfile(out, 'peaks.csv'));
times = readtable(fullfile(out, 'timing.csv'));
assert(height(R) == 625 && nnz(R.actual) == 450 && isequal(R.actual, R.detected, R.valid))
D = R(R.actual == 1, :);
v = zeros(height(D), 21);
i = 0;
for j = 1:height(T)
    file = sprintf('trial_%03d.mat', j);
    load(fullfile(out, file), 'info', 'ids', 'p')
    x = load(fullfile(base, file), 'S', 'file');
    load(fullfile(source.base, x.file), 'truth')
    assert(isequal(ids, truth.path_ids))
    for l = ids
        i = i + 1;
        assert(D.ris(i) == l && D.scenario(i) == T.scenario(j) && D.trial(i) == T.trial(j) && D.snr_db(i) == T.snr_db(j))
        k = find(truth.path_ids == l);
        r = info.ris{l};
        assert(all(vecnorm(r.coarse) <= 1 + 1e-12) && all(vecnorm(r.refined) <= 1 + 1e-12))
        gaps = vecnorm(r.coarse - circshift(r.coarse, 1, 2));
        assert(all(gaps > 2 * cfg.music_disk_step) && all(diff(r.coarse_score) <= 0))
        assert(all(r.score >= r.coarse_score - 1e-12) && r.score(r.winner) >= r.score(1))
        scores = [r.score r.coarse_score info.ue{l}.score info.delay{l}.score];
        assert(all(scores >= -1e-12 & scores <= 1 + 1e-12))
        u = cfg.ue_position - cfg.ris_positions(:, l);
        uv = u([1 3]) / norm(u);
        assert(abs(norm(r.uv - uv) - D.uv_error(i)) < 1e-12)
        direction = @(a, b) 1 - abs((a / norm(a))' * (b / norm(b)))^2;
        e = [direction(truth.A(:, k), x.S{end, 1}(:, l)) ...
            direction(truth.C(:, k), x.S{end, 3}(:, l)) direction(truth.D(:, k), x.S{end, 4}(:, l))];
        v(i, :) = [uv.' r.uv.' (r.uv - uv).' p.phi_u(l) - truth.phi_u(l + 1) ...
            p.phi_x(l) - truth.phi_x(l) p.phi_z(l) - truth.phi_z(l) e ...
            info.ue{l}.exitflag info.delay{l}.exitflag r.score(r.winner) ...
            r.score(r.winner) - r.score(1) norm(r.uv - r.refined(:, 1)) ...
            min(gaps) sum(r.exitflag <= 0) times.seconds(j) max([NaN r.score(r.refined(1, :) > 0)])];
    end
end
names = {'true_x','true_z','est_x','est_z','dx','dz','ue_raw','x_raw','z_raw', ...
    'err_A','err_C','err_D','ue_flag','delay_flag','score','gain','shift','spacing','bad_flags','sample_seconds','right_score'};
D = [D array2table(v, 'VariableNames', names)];
D.ue_direction = D.ue_raw / (2 * pi * cfg.spacing / cfg.wavelength);
writetable(D, fullfile(out, 'diagnostics.csv'))
keys = {'scenario','snr_db','trial','seed','ris'};
alert = D.uv_error > 0.1 | D.peak_mismatch | D.winner > 1 | D.bad_flags | D.ue_flag <= 0 | D.delay_flag <= 0;
[~, worst] = max(D.uv_error);
[~, rival] = max(D.right_score);
alert([worst rival]) = true;
D.Properties.VariableNames{'score'} = 'final_score';
writetable(innerjoin(D(alert, :), P, 'Keys', keys), fullfile(out, 'review.csv'))
metrics = {'ue_error','delay_ns','range_m','x_wrapped','z_wrapped','coarse_error','single_error','uv_error', ...
    'ue_raw','ue_direction','x_raw','z_raw','dx','dz'};
for fields = {{'snr_db'}, {'ris'}, {'scenario'}, {'snr_db','ris'}, {'scenario','snr_db','ris'}}
    [G, U] = findgroups(D(:, fields{1}));
    for name = string(metrics)
        U.(name) = splitapply(@(x) sqrt(mean(x.^2)), D.(name), G);
    end
    for m = 1:3
        U.("wins" + m) = splitapply(@sum, double(D.winner == m), G);
    end
    U.nonpositive = splitapply(@sum, D.bad_flags, G);
    U.flips = splitapply(@sum, double(D.true_x .* D.est_x < 0), G);
    U.max_error = splitapply(@max, D.uv_error, G);
    writetable(U, fullfile(out, ['rmse_' strjoin(fields{1}, '_') '.csv']))
end
[G, U] = findgroups(times(:, {'scenario','snr_db'}));
U.mean_seconds = splitapply(@mean, times.seconds, G);
U.median_seconds = splitapply(@median, times.seconds, G);
writetable(U, fullfile(out, 'runtime.csv'))
end
