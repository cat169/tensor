function audit_als_results(out, levels)
% 用原始快照复核三种异常：设计退化、分量收缩、方向交叉。
k = 0;
j = 0;
for snr = levels.'
    for trial = 1:10
        load(fullfile(out, sprintf('snr%d_trial%02d.mat', snr, trial)), ...
            'sets', 'ha', 'hd', 'info', 'Y', 'truth', 'cfg');
        scale = hd.scale;
        ref = {truth.A, truth.C, truth.D};
        init = info.factors;
        YB = reshape(permute(Y, [2 1 3 4]), cfg.NB, []) / scale;
        for g = 1:4
            F = sets{g};
            bad = false;
            min_rank = 5;
            design_rank = 5;
            lambda = nan(1, 5);
            if g == 1 || g == 4
                h = ha;
                if g == 4
                    h = hd;
                end
                lambda = h.shared_precision(end, :);
                bad = any(~isfinite(h.shared_precision(:))) || any(~isfinite(h.noise_precision)) ...
                    || any(h.noise_precision <= 0);
            end
            prev = init;
            for t = 1:cfg.max_iter
                cur = F(t, :);
                for f = 1:4
                    bad = bad || any(~isfinite(cur{f}(:)));
                    min_rank = min(min_rank, rank(cur{f}));
                end
                if g == 2
                    z = [vecnorm(prev{4}) .* vecnorm(prev{3}); ...
                        vecnorm(prev{4}) .* vecnorm(cur{1}); vecnorm(cur{3}) .* vecnorm(cur{1})];
                    design_rank = min(design_rank, sum(all(z > 0, 1)));
                elseif g == 3
                    design_rank = min([design_rank rank(khatri_rao(prev{4}, prev{3}, cur{2})) ...
                        rank(khatri_rao(prev{4}, cur{2}, cur{1})) rank(khatri_rao(cur{3}, cur{2}, cur{1}))]);
                end
                T = khatri_rao(cur{4}, cur{3}, cur{1}).';
                if g == 2
                    loss(t) = norm(info.components - T, 'fro') / norm(info.components, 'fro');
                else
                    loss(t) = norm(YB - cur{2} * T, 'fro') / norm(YB, 'fro');
                end
                prev = cur;
            end
            % A 只依据几何 BS 列相似度排列，与正式评分一致。
            order = 1:5;
            if g == 1
                P = perms(order);
                sim = abs(unit(init{2})' * unit(cur{2}));
                indices = sub2ind(size(sim), repmat(order, size(P, 1), 1), P);
                [~, b] = max(sum(sim(indices), 2));
                order = P(b, :);
            end
            if g == 1 || g == 4
                design_rank = NaN;
            end
            for l = 1:5
                m = order(l);
                true_path = kron(truth.D(:, l), kron(truth.C(:, l), kron(truth.B(:, l), truth.A(:, l))));
                start = scale * kron(init{4}(:, l), kron(init{3}(:, l), kron(init{2}(:, l), init{1}(:, l))));
                est = scale * kron(cur{4}(:, m), kron(cur{3}(:, m), kron(cur{2}(:, m), cur{1}(:, m))));
                ratio = norm(est)^2 / norm(true_path)^2;
                cross = nan(1, 3);
                for f = 1:3
                    idx = [1 3 4];
                    y = unit(cur{idx(f)}(:, m));
                    own(f) = abs(unit(ref{f}(:, l))' * y);
                    if l == 1 || l == 5
                        cross(f) = abs(unit(ref{f}(:, 6 - l))' * y);
                    end
                end
                j = j + 1;
                path_stats(j, :) = [snr trial g l m norm(start - true_path)^2 / norm(true_path)^2 ...
                    ratio lambda(m) own cross];
            end
            k = k + 1;
            audit(k, :) = [snr trial g bad min_rank design_rank loss(50) loss(100) ...
                max(diff(loss)) info.ls_seconds info.hosvd_seconds];
        end
    end
end
A = array2table(audit, 'VariableNames', {'SNR','Trial','Group','Bad','MinFactorRank', ...
    'MinDesignRank','Objective50','Objective100','MaxIncrease','LS','HOSVD'});
D = array2table(path_stats,'VariableNames', {'SNR','Trial','Group','RIS','Column','LSInitNMSE', ...
    'EnergyRatio','Lambda','OwnA','OwnC','OwnD','CrossA','CrossC','CrossD'});
writetable(A, fullfile(out, 'audit.csv'))
writetable(D, fullfile(out, 'directions.csv'))
end

function U = unit(X)
% 沿用原评价对零列的定义。
n = vecnorm(X);
U = X ./ (n + (n == 0));
end
