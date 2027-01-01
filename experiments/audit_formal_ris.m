function audit_formal_ris(out)
% 读取已完成批次的各条件 MAT，复核汇总并导出轻量逐样本诊断。
addpath('src')
files = dir(fullfile(out, 'scene_*.mat'));
rows = cell(numel(files), 1);
groups = rows;
for k = 1:numel(files)
    load(fullfile(out, files(k).name), 'trials', 'condition', 'summary', 'cfg')
    n = condition.num_trials;
    assert(numel(trials) == n && isequal([trials.seed], condition.random_seed + (0:n - 1)))
    check = evaluate_performance(trials, summary.scene, condition);
    assert(isequaln(check, summary(:, 1:end - 1)))
    s = table();
    s.scene = repmat(summary.scene, n, 1);
    s.snr_db = repmat(condition.snr_db, n, 1);
    s.trial = (1:n).';
    for name = ["seed" "correct" "missed" "false_alarm" "invalid_paths" "nmse" "error_m" ...
            "peb_m" "exitflag" "generate_ms" "vbcp_ms" "music_ls_ms" "wnls_ms" "bounds_ms"]
        s.(name) = [trials.(name)].';
    end
    s.xyz_m = [trials.position].';
    s.mask = strings(n, 1);
    s.max_uv = nan(n, 1);
    s.max_path = nan(n, 1);
    s.flips = zeros(n, 1);
    s.wraps = zeros(n, 1);
    s.large_uv = zeros(n, 1);
    s.max_delay_ns = nan(n, 1);
    s.flip_ids = strings(n, 1);
    s.matched_count = zeros(n, 1);
    s.delay_ns = nan(n, 1);
    s.ue_rad = nan(n, 1);
    s.x_rad = nan(n, 1);
    s.z_rad = nan(n, 1);
    scale = 2 * pi * cfg.spacing / cfg.wavelength;
    offset = cfg.bs_position - cfg.ris_positions;
    mu = offset(1, :) ./ vecnorm(offset);
    for j = 1:n
        t = trials(j);
        s.mask(j) = "R" + sprintf('%d', t.est.active);
        ids = find(t.matched);
        if ~isempty(ids)
            uv = vecnorm(t.direction_error(:, ids), 2, 1);
            [s.max_uv(j), loc] = max(uv);
            s.max_path(j) = ids(loc);
            s.large_uv(j) = nnz(uv > 0.1);
            x0 = t.truth.phi_x(ids) / scale - mu(ids);
            x1 = t.est.phi_x(ids) / scale - mu(ids);
            s.flips(j) = nnz(x0 .* x1 < 0);
            s.flip_ids(j) = "R" + sprintf('%d', ids(x0 .* x1 < 0));
            s.matched_count(j) = numel(ids);
            err = sqrt(mean(t.channel_error(:, ids).^2, 2));
            s.delay_ns(j) = 1e9 * err(1);
            s.ue_rad(j) = err(2);
            s.x_rad(j) = err(3);
            s.z_rad(j) = err(4);
            s.wraps(j) = nnz(any(abs(t.direction_error(:, ids) * scale) > pi, 1));
            s.max_delay_ns(j) = 1e9 * max(abs(t.channel_error(1, ids)));
        end
    end
    % 判错及非正退出时返回的有限位置均保留。最大五次占每格平方误差比例。
    finite = isfinite(s.error_m);
    e = sort(s.error_m(finite), 'descend');
    q = summary;
    q.wrong_rmse_m = sqrt(mean(s.error_m(finite & ~s.correct).^2));
    q.wrong_finite = nnz(finite & ~s.correct);
    q.median_m = median(e);
    q.p90_m = prctile(e, 90);
    q.p95_m = prctile(e, 95);
    q.max_m = max([NaN; e]);
    q.top5_fraction = sum(e(1:min(5, end)).^2) / sum(e.^2);
    q.ratio = q.rmse_m / q.peb_m;
    q.flips = sum(s.flips);
    q.wraps = sum(s.wraps);
    q.large_uv = sum(s.large_uv);
    rows{k} = s;
    groups{k} = q;
end
keys = {'scene','snr_db'};
samples = sortrows(vertcat(rows{:}), [keys {'trial'}]);
detail = sortrows(vertcat(groups{:}), keys);
writetable(samples, fullfile(out, 'samples.csv'))
writetable(detail, fullfile(out, 'detail.csv'))
end
