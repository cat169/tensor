function analyze_ls(folder)
% A、B 读取历史结果，C 与敏感性组 S 仅读本次文件，不重跑任何分解。
root = fileparts(fileparts(mfilename('fullpath')));
old = path;
restore = onCleanup(@() path(old));
addpath(fullfile(root, 'src'));
load(fullfile(folder, 'inputs.mat'), 'source', 'first');
load(fullfile(source, 'geometry.mat'), 'B', 'noise_gain');
hist_csv = readtable(fullfile(source, 'samples.csv'));
steps = [1 2 5 10 20 50 100 200 300 500];
n = 0;
k = 0;
m = 0;
for scene = 1:3
    for trial = 1:10
        name = sprintf('scene%d_trial%02d.mat', scene, trial);
        b = load(fullfile(source, name));
        c = load(fullfile(folder, name));
        idx = find(first(:, 1) == scene & first(:, 2) == trial);
        for g = 1:(3 + 10 * numel(idx))
            seed = NaN;
            ls = NaN;
            hosvd = NaN;
            historical = NaN;
            if g <= 2
                H = b.histories{g};
                rounds = steps;
                F = cell(numel(steps), 4);
                F(ismember(steps, b.steps), :) = b.factors{g};
                seconds = b.core(g);
                mask = hist_csv.Scene == scene & hist_csv.Trial == trial & hist_csv.Group == g;
                historical = hist_csv.Offline(find(mask, 1));
                seed = b.seed;
            elseif g == 3
                H = c.history;
                F = [c.info.factors; c.snapshots(steps, :)];
                rounds = [0 steps];
                seconds = c.seconds;
                ls = c.info.ls_seconds;
                hosvd = c.info.hosvd_seconds;
            else
                rep = g - 3;
                r = load(fullfile(folder, sprintf('random_%02d_%02d.mat', idx, rep)));
                H = r.history;
                F = r.snapshots(steps, :);
                rounds = steps;
                seconds = r.seconds;
                seed = r.seed;
            end
            timer = tic;
            key = [scene trial min(g, 4) max(0, g - 3)];
            [s, p, cross] = ls_score(b, F(end, :), H, B, g ~= 1);
            n = n + 1;
            samples(n, :) = [key seed s];
            paths((n - 1) * 5 + (1:5), :) = [repmat(key, 5, 1) p];
            pair((n - 1) * 2 + (1:2), :) = [repmat(key, 2, 1) [1;5] cross];

            %% 每个可用检查点按原始候选编号记录，删列后保留 NaN
            for t = 1:numel(rounds)
                i = rounds(t);
                if i == 0
                    shape = b.cfg.prior_shape + b.cfg.NU + b.cfg.G + b.cfg.K;
                    lambda = repmat(shape / b.cfg.initial_shared_rate, 1, b.cfg.L);
                    gamma = numel(b.Y) / b.cfg.initial_noise_rate / H.scale^2;
                else
                    lambda = H.shared_precision(i, :);
                    gamma = H.noise_precision(i);
                end
                ids = isfinite(lambda);
                norms = nan(3, b.cfg.L);
                v = NaN;
                residual = NaN;
                % 旧文件在 1、2、5、20 轮只有精度和秩，均值不插值。
                if g > 2 || ismember(i, b.steps)
                    x = H.scale * (F{t, 1} * khatri_rao(F{t, 4}, F{t, 3}, F{t, 2}).');
                    v = norm(x(:) - b.truth.channel(:))^2 / norm(b.truth.channel(:))^2;
                    residual = norm(b.Y(:) - x(:));
                    norms(:, ids) = [vecnorm(F{t, 1}); vecnorm(F{t, 3}); vecnorm(F{t, 4})];
                end
                k = k + 1;
                convergence(k, :) = [key i v 10 * log10(v) nnz(ids) gamma ...
                    residual residual / norm(b.Y(:)) lambda lambda / min(lambda) ...
                    norms(1, :) norms(2, :) norms(3, :)];
            end
            vb = seconds;
            if g == 3
                vb = seconds - ls - hosvd;
                % 解混误差以无噪声三阶分量为参考，空路径参考为零。
                for l = 1:b.cfg.L
                    y = zeros(b.cfg.NU * b.cfg.G * b.cfg.K, 1);
                    if b.cfg.path_status(l + 1)
                        j = find(b.truth.path_ids == l);
                        y = kron(b.truth.D(:, j), kron(b.truth.C(:, j), b.truth.A(:, j)));
                    end
                    dx = H.scale * c.info.components(l, :).' - y;
                    z = H.scale * kron(F{1, 4}(:, l), kron(F{1, 3}(:, l), F{1, 1}(:, l)));
                    m = m + 1;
                    noise(m, :) = [scene trial l b.cfg.path_status(l + 1) noise_gain(l) ...
                        mean(abs(dx).^2) / b.truth.noise_variance norm(dx)^2 norm(z - y)^2 norm(y)^2];
                end
            end
            timing(n, :) = [key ls hosvd vb seconds toc(timer) historical];
        end
    end
end
head = ["Scene" "Trial" "Group" "Repeat"];
S = array2table(samples, 'VariableNames', [head "Seed" "Linear" "NMSE" "Rank" "TruthRank" ...
    "Exact" "Swap" "Mixed" "Other" "ErrA" "ErrC" "ErrD" "Gamma" "GammaRatio" ...
    "Residual" "RelativeResidual" "FalseAlarm" "Miss" "Detected" + string(1:5) "Deleted" + string(1:5)]);
P = array2table(paths, 'VariableNames', [head "RIS" "Active" "Detected" "Original" ...
    "DeletedAt" "ErrA" "ErrC" "ErrD" "PathLinearNMSE" "FalseEnergy" "EstimateEnergy"]);
X = array2table(pair, 'VariableNames', [head "RIS" "OwnA" "OwnC" "OwnD" "CrossA" "CrossC" "CrossD"]);
R = array2table(timing, 'VariableNames', [head "LS" "HOSVD" "VB" "Total" "Offline" "HistoricalOffline"]);
N = array2table(noise, 'VariableNames', ["Scene" "Trial" "RIS" "Active" "Theory" "Measured" "LSErrorEnergy" "HOSVDErrorEnergy" "TrueEnergy"]);
fields = [head "Round" "Linear" "NMSE" "Rank" "Gamma" "Residual" "RelativeResidual"];
for field = ["Lambda" "Ratio" "NormA" "NormC" "NormD"]
    fields = [fields field + string(1:5)];
end
D = array2table(convergence, 'VariableNames', fields);
writetable(S(S.Group <= 3, :), fullfile(folder, 'samples.csv'));
writetable(S(S.Group == 4, :), fullfile(folder, 'sensitivity.csv'));
writetable(P, fullfile(folder, 'paths.csv'));
writetable(X, fullfile(folder, 'cross.csv'));
writetable(R, fullfile(folder, 'timing.csv'));
writetable(N, fullfile(folder, 'demixing.csv'));
writetable(D, fullfile(folder, 'convergence.csv'));
ls_summary(S, R, D, first, folder);
end
