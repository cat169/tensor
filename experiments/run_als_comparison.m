function out = run_als_comparison()
% 无输入。从项目根目录执行，返回本批次 CSV 输出目录。
addpath('src')
cfg = config();
cfg.path_status = [0 1 1 1 1 1];
cfg.initial_rank = cfg.L;
cfg.prune_enable = false;
cfg.max_iter = 100;
cfg.num_trials = 10;
out = fullfile('results', ['als_' datestr(now, 'yyyymmdd_HHMMSS_FFF')]);
assert(~isfolder(out))
mkdir(out)
previous = rng;
restore_rng = onCleanup(@() rng(previous));
rows = [];
paths = [];
curves = [];

%% 同一试验跨 SNR 复用随机序列，随机初始化另设种子
for snr = -10:10:30
    cfg.snr_db = snr;
    for trial = 1:cfg.num_trials
        seed = cfg.random_seed + trial - 1;
        rng(seed, 'twister')
        [Y, ~, truth] = generate_signal(cfg);
        rng(seed + 10000, 'twister')
        timer = tic;
        [~, ~, ~, ~, ha, sa] = vbcp(Y, cfg);
        seconds(1) = toc(timer);
        timer = tic;
        [~, ~, ~, ~, hd, sd, info] = vbcp_known_B(Y, cfg, @init_known_B_ls);
        seconds(4) = toc(timer);
        assert(all(ha.rank == cfg.L) && all(hd.rank == cfg.L))
        assert(ha.scale == hd.scale)
        scale = hd.scale;
        Yn = Y / scale;
        init_seconds = info.ls_seconds + info.hosvd_seconds;
        timer = tic;
        sb = als_independent(Yn, info, cfg.max_iter);
        seconds(2) = toc(timer) + init_seconds;
        timer = tic;
        sc = als_joint_known_B(Yn, info, cfg.max_iter);
        seconds(3) = toc(timer) + init_seconds;
        sets = {sa, sb, sc, sd};

        % 计时结束后仅在本地保留快照，用于离线复核秩和收缩。
        file = sprintf('snr%d_trial%02d.mat', snr, trial);
        save(fullfile(out, file), 'sets', 'ha', 'hd', 'cfg', 'Y', 'truth', 'info', 'seed', 'seconds');

        %% 离线恢复物理尺度并保存逐轮曲线
        H = reshape(truth.channel, cfg.NU, []);
        for group = 1:4
            key = [snr trial seed group];
            S = sets{group};
            for t = 1:cfg.max_iter
                [A, B, C, D] = S{t, :};
                X = scale * A * khatri_rao(D, C, B).';
                nmse = norm(X - H, 'fro')^2 / norm(H, 'fro')^2;
                fit = norm(X - reshape(Y, cfg.NU, []), 'fro')^2 / norm(Y(:))^2;
                curves(end + 1, :) = [key t nmse fit];
            end

            % A 组仅按已知 BS 响应做一对一匹配，穷举 5! 种排列。
            if group == 1
                P = perms(1:cfg.L);
                scores = similarity(info.factors{2}, B);
                ids = sub2ind(size(scores), repmat(1:cfg.L, size(P, 1), 1), P);
                [~, best] = max(sum(sqrt(scores(ids)), 2));
                order = P(best, :);
                A = A(:, order);
                B = B(:, order);
                C = C(:, order);
                D = D(:, order);
            end
            eA = 1 - similarity(truth.A, A);
            eC = 1 - similarity(truth.C, C);
            eD = 1 - similarity(truth.D, D);
            cost = (eA + eC + eD) / 3;
            swap = cost(1, 5) + cost(5, 1) < cost(1, 1) + cost(5, 5);
            rows(end + 1, :) = [key truth.snr_db nmse seconds(group) swap];
            for l = 1:cfg.L
                x = scale * kron(kron(D(:, l), C(:, l)), kron(B(:, l), A(:, l)));
                h = kron(kron(truth.D(:, l), truth.C(:, l)), kron(truth.B(:, l), truth.A(:, l)));
                err = norm(x - h)^2 / norm(h)^2;
                paths(end + 1, :) = [key l err eA(l, l) eC(l, l) eD(l, l)];
            end
        end
    end
    samples = save_rows(out, 'samples', rows, {'actual_snr','nmse','seconds','swap15'});
    save_rows(out, 'paths', paths, {'ris','nmse','error_A','error_C','error_D'});
    save_rows(out, 'convergence', curves, {'iteration','nmse','relative_residual_sq'});
    summary = groupsummary(samples, {'snr_db','algorithm'}, 'mean', {'nmse','seconds','swap15'});
    summary.nmse_db = 10 * log10(summary.mean_nmse);
    writetable(summary, fullfile(out, 'summary.csv'))
end
end

function score = similarity(U, V)
% 逐列平方相关性，零列无方向信息。
U = U ./ (vecnorm(U) + (vecnorm(U) == 0));
V = V ./ (vecnorm(V) + (vecnorm(V) == 0));
score = abs(U' * V).^2;
end

function T = save_rows(out, name, data, extra)
% 首四列为配对键，算法编号转为 A 至 D。
names = [{'snr_db','trial','seed','algorithm'} extra];
T = array2table(data, 'VariableNames', names);
T.algorithm = categorical(T.algorithm, 1:4, {'A','B','C','D'});
writetable(T, fullfile(out, [name '.csv']))
end
