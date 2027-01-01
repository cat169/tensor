function audit_position(out)
% 输入定位批次目录，独立复核位置下界，按场景、信噪比及全体统计误差。
load(fullfile(out, 'samples.mat'), 'samples', 'fit')
cfg = config();
p = cfg.ue_position;
n = height(samples);
assert(n == 125)
audit = samples(:, 1:4);
stats = zeros(n, 8);
for i = 1:n
    x = load(fullfile(out, sprintf('trial_%03d.mat', i)));
    t = x.truth;
    ids = t.path_ids;
    rho = t.rho(ids + 1).';
    % 独立对物理位置差分，复增益固定，直接在位置与增益的联合实 FIM 上消元。
    step = 1e-4 * eye(3);
    D = zeros(numel(x.Y), 3);
    wave = @(v) physical(v, ids, x.Omega, t.B, fit);
    S = wave(p);
    for k = 1:3
        D(:, k) = (wave(p + step(:, k)) - wave(p - step(:, k))) * rho / 2e-4;
    end
    G = [D S 1i * S];
    v = norm(t.channel(:))^2 / numel(x.Y) / 10^(samples.snr_db(i) / 10);
    F = 2 / v * real(G' * G);
    b = 4:size(F, 1);
    J = F(1:3, 1:3) - F(1:3, b) * (F(b, b) \ F(b, 1:3));
    peb = sqrt(trace(J \ eye(3)));
    assert(abs(peb / x.r.peb - 1) < 1e-7)
    assert(isequal(x.initial, x.positions(:, 1)))
    stats(i, :) = [peb abs(peb / x.r.peb - 1) cond(S) min(eig(x.J0)) min(eig(J)) ...
        norm(x.positions(:, 2) - x.initial) norm(x.positions(:, 3) - x.initial) ...
        norm(x.Y(:) - t.channel(:))^2 / (v * numel(x.Y))];
end
names = {'independent_peb','relative_diff','cond_S','min_true','min_position','nls_step','wnls_step','noise_ratio'};
audit = [audit array2table(stats, 'VariableNames', names)];
writetable(audit, fullfile(out, 'audit.csv'))
%% 场景 0 和 SNR NaN 分别代表全场景和全信噪比。
U = table();
for scene = 0:5
    for snr = [-10:10:30 NaN]
        s = samples((scene == 0 | samples.scenario == scene) & (isnan(snr) | samples.snr_db == snr), :);
        r = table(scene, snr);
        r.count = height(s);
        r.peb = sqrt(mean(s.peb.^2));
        r.rmse = sqrt(mean(s.error.^2, 1));
        r.axis_rmse = sqrt(mean(s.xyz_error.^2, 1));
        r.bias_xyz = mean(s.xyz_error, 1);
        r.bias_norm = vecnorm(reshape(r.bias_xyz, 3, []));
        r.centered_rms = sqrt(sum(reshape(mean((s.xyz_error - r.bias_xyz).^2, 1), 3, []), 1));
        r.median = median(s.error, 1);
        r.p90 = prctile(s.error, 90, 1);
        r.p95 = prctile(s.error, 95, 1);
        r.maximum = max(s.error, [], 1, 'includenan');
        r.mean_ms = mean(s.ms, 1);
        r.median_ms = median(s.ms, 1);
        r.nls_gain_pct = 100 * (1 - r.rmse(2) / r.rmse(1));
        r.wnls_gain_pct = 100 * (1 - r.rmse(3) / r.rmse(2));
        r.gap_m = r.rmse - r.peb;
        r.ratio = r.rmse / r.peb;
        r.below = r.ratio < 1;
        r.missed = sum(s.missed);
        r.false_alarm = sum(s.false_alarm);
        r.invalid = sum(~isfinite(s.error), 1);
        r.nonpositive = sum(s.exitflag <= 0, 1);
        r.win_count = sum(s.error(:, 3) < s.error(:, 2));
        U = [U; r];
    end
end
writetable(U, fullfile(out, 'performance.csv'))
save(fullfile(out, 'audit.mat'), 'audit', 'U')
end

function S = physical(p, ids, Omega, B, cfg)
% 独立从几何生成物理响应，时延以秒计，真实基站阵列固定。
q = 2 * pi * cfg.spacing / cfg.wavelength;
a = @(n, phi) exp(1i * (0:n - 1).' * phi);
S = zeros(cfg.NU * cfg.NB * cfg.G * cfg.K, numel(ids));
for k = 1:numel(ids)
    l = ids(k);
    b = cfg.ris_positions(:, l) - cfg.bs_position;
    u = cfg.ris_positions(:, l) - p;
    phase = -q * (b / norm(b) + u / norm(u));
    tau = (norm(b) + norm(u)) / cfg.c;
    U = a(cfg.NU, q * u(2) / norm(u));
    C = Omega(:, :, l).' * kron(a(cfg.Nz, phase(3)), a(cfg.Nx, phase(1)));
    D = a(cfg.K, -2 * pi * cfg.delta_f * tau);
    H = (U * B(:, k).') .* reshape(C, 1, 1, []) .* reshape(D, 1, 1, 1, []);
    S(:, k) = H(:);
end
end
