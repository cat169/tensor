function analyze_component_energy(out)
% 从两批快照生成逐轮 MAT、末轮逐列诊断和离线判决表，不调用推断。
addpath('src')
load(fullfile(out, 'settings.mat'), 'fit', 'base', 'T')
epsilons = [0 1e-12 1e-10 1e-8 1e-6 1e-4 1e-3 1e-2 1e-1];
samples = table();
paths = table();
decisions = table();
for j = 1:height(T)
    b = load(fullfile(out, sprintf('trial_%03d.mat', j)));
    a = load(fullfile(base, b.file));
    truth = a.truth;
    key = T(j, 1:4);
    assert(isequal(a.Y, b.Y))
    for group = ["A" "B"]
        x = a;
        if group == "B"
            x = b;
        end
        z = trajectory(x, b.info.factors, fit, truth.channel);
        save(fullfile(out, sprintf('energy_%03d_%s.mat', j, group)), 'z', 'key')
        [m, p] = evaluate_path_detection(x.S(end, :), x.h.column_ids, x.h.scale, b.info.factors{2}, truth, "C");
        active = logical(p.actual.');
        eta = z.eta(end, :);
        q = key;
        q.group = group;
        q.seconds = x.seconds;
        q.nmse = z.nmse(end);
        q.nmse50 = z.nmse(51);
        q.nmse90 = z.nmse(91);
        q.delta_db = 10 * log10(q.nmse / T.nmse(j));
        q.exact = double(m.exact);
        q.retained = m.retained_rank;
        q.active_min = min(eta(active));
        q.inactive_max = max([NaN eta(~active)]);
        q.residual = sum(z.physical(end, ~active));
        q.all_zero_rounds = nnz(z.empty);
        if group == "A"
            assert(abs(q.delta_db) < 1e-9)
            ref = q.nmse;
        end
        q.delta_db = 10 * log10(q.nmse / ref);
        q.delta_linear = q.nmse - ref;
        samples = [samples; q];
        p.eta = eta.';
        p.energy = z.energy(end, :).';
        p.physical = z.physical(end, :).';
        p.relative = z.relative(end, :).';
        p.lambda = z.lambda(end, :).';
        p.first_zero = first_round(z.zero);
        p.first_all_zero = first_round(z.all_three);
        p.first_energy_zero = first_round(z.energy == 0 & z.present);
        p.underflow = sum(z.underflow).';
        p.physical_underflow = sum(z.physical == 0 & z.present & ~z.zero).';
        p.reactivated = any(z.zero(1:end - 1, :) & ~z.zero(2:end, :) & z.present(2:end, :)).';
        p.min_live_db = min(z.live_db, [], 1, 'omitnan').';
        p.rebound = any(z.live_db(1:end - 1, :) <= -120 & z.live_db(2:end, :) > -120).';
        paths = [paths; [repmat(q(:, 1:5), 5, 1) p]];
    end
    % 严格非零沿用上一轮物理能量判据。正门限不使用真值。
    for epsilon = epsilons
        keep = eta > epsilon;
        if epsilon == 0
            keep = z.physical(end, :) > 0;
        end
        r = key;
        r.epsilon = epsilon;
        r.tp = nnz(keep & active);
        r.fn = nnz(~keep & active);
        r.fp = nnz(keep & ~active);
        r.tn = nnz(~keep & ~active);
        r.rank_ok = double(nnz(keep) == nnz(active));
        r.exact = double(isequal(keep, active));
        r.nmse = 1;
        if any(keep)
            F = cellfun(@(v) v(:, keep), b.S(end, :), 'UniformOutput', false);
            r.nmse = channel_error(F, b.h.scale, truth.channel);
        end
        decisions = [decisions; r];
    end
end
writetable(samples, fullfile(out, 'samples.csv'))
writetable(paths, fullfile(out, 'paths.csv'))
save(fullfile(out, 'decisions.mat'), 'decisions', 'samples', 'paths')
summarize_energy(out)
end

function t = first_round(mask)
% 第零行对应初始化，未发生事件返回 NaN。
[hit, t] = max(mask, [], 1);
t = t.' - 1;
t(~hit) = NaN;
end

function z = trajectory(x, init, cfg, H)
% 已删除列只有重构贡献为零，范数和精度保留缺失值。
S = [init; x.S];
s = x.h.scale;
shape = cfg.prior_shape + cfg.NU + cfg.G + cfg.K;
z.lambda = [repmat(shape / cfg.initial_shared_rate, 1, cfg.L); x.h.shared_precision];
z.relative = z.lambda ./ min(z.lambda, [], 2);
z.noise = [numel(H) / cfg.initial_noise_rate / s^2; x.h.noise_precision];
z.present = ~isnan(z.lambda);
z.norms = nan(size(S, 1), cfg.L, 4);
z.nmse = zeros(size(S, 1), 1);
for t = 1:size(S, 1)
    for k = 1:4
        % norm 采用缩放求范数，保留极小非零列。
        for l = find(z.present(t, :))
            id = nnz(z.present(t, 1:l));
            v = S{t, k}(:, id);
            z.norms(t, l, k) = norm(v);
            assert((norm(v) == 0) == all(v == 0))
        end
    end
    z.nmse(t) = channel_error(S(t, :), s, H);
end
z.zero = any(z.norms == 0, 3);
z.all_three = all(z.norms(:, :, [1 3 4]) == 0, 3);
z.energy = prod(z.norms.^2, 3);
z.energy(~z.present) = 0;
z.physical = s^2 * z.energy;
z.underflow = z.present & ~z.zero & z.energy == 0;
z.db = 20 * sum(log10(z.norms), 3);
z.db(~z.present) = -Inf;
z.empty = all(z.energy == 0, 2);
z.eta_db = z.db - max(z.db, [], 2);
z.eta = z.energy ./ max(z.energy, [], 2);
z.eta(z.empty, :) = 10.^(z.eta_db(z.empty, :) / 10);
z.live_db = z.eta_db;
z.live_db(~isfinite(z.live_db)) = NaN;
end

function e = channel_error(F, s, H)
% 物理尺度下相干叠加所有入选路径。
[A, B, C, D] = F{:};
X = s * A * khatri_rao(D, C, B).';
e = norm(X(:) - H(:))^2 / norm(H(:))^2;
end
