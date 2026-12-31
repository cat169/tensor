function audit_detection(out, previous)
% 输入本轮及上轮目录，逐样本复核身份、剪枝、收敛和历史配对，输出诊断表。
addpath('src')
T = readtable(fullfile(out, 'samples.csv'), 'TextType', 'string');
P = readtable(fullfile(out, 'paths.csv'));
K = readtable(fullfile(out, 'columns.csv'));
assert(height(T) == 375 && height(P) == 1875)
D = T(:, 1:5);
D.actual = strings(height(T), 1);
D.hard = D.actual;
D.effective = D.actual;
data = nan(height(T), 9);
for j = 1:height(T)
    s = T.scenario(j);
    n = T.snr_db(j);
    t = T.trial(j);
    g = T.group(j);
    file = sprintf('S%d_%d_%d_%s.mat', s, n, t, g);
    load(fullfile(out, file), 'S', 'truth', 'Y', 'h', 'key')
    assert(isequal(key, T(j, 1:5)))
    if g == "A"
        obs = Y;
    end
    assert(isequal(obs, Y) && all(cellfun(@(x) all(isfinite(x(:))), S(:))))
    p = P(5 * (j - 1) + (1:5), :);
    for name = ["actual" "hard" "effective"]
        D.(name)(j) = "R" + join(fillmissing(string(p.(name)), "constant", "?"), "");
    end
    c = K(K.scenario == s & K.snr_db == n & K.trial == t & string(K.group) == g, :);
    assert(isequal(c.column_id.', h.column_ids))
    if g ~= "B"
        events = find(~cellfun(@isempty, h.deleted_ids));
        if ~isempty(events)
            data(j, 1:2) = events([1 end]).';
        end
        r = h.shared_precision ./ min(h.shared_precision, [], 2);
        data(j, 3) = max(r(end, :));
        assert(all(isfinite(h.noise_precision)) && all(h.noise_precision > 0))
        if g == "C"
            assert(all(ismember(truth.path_ids, h.column_ids)))
        end
    end
    % 同时有两条可评价路径时，比较三个未知因子的交叉与原配相似度。
    if all(p.actual([1 5]) & p.effective([1 5]))
        [~, ix] = ismember([1 5], c.ris_id);
        score = zeros(2);
        F = {truth.A, truth.B, truth.C, truth.D};
        for k = [1 3 4]
            x = F{k}(:, [1 end]);
            y = S{end, k}(:, ix);
            score = score + abs((x ./ vecnorm(x))' * (y ./ vecnorm(y))).^2 / 3;
        end
        data(j, 4) = trace(fliplr(score)) - trace(score);
    end
    for u = [50 90 100]
        [A, B, C, E] = S{u, :};
        X = h.scale * A * khatri_rao(E, C, B).';
        data(j, 4 + find([50 90 100] == u)) = 20 * log10(norm(X(:) - truth.channel(:)) / norm(truth.channel(:)));
    end
    assert(abs(data(j, 7) - 10 * log10(T.nmse(j))) < 1e-9)
    if s == 1
        old = load(fullfile(previous, sprintf('snr%d_trial%02d.mat', n, t)));
        assert(isequal(old.Y, Y) && old.seed == T.seed(j) && ~old.cfg.prune_enable)
        ref = old.sets{find(g == ["A" "B" "C"]) + (g ~= "A")};
        data(j, 8) = isequal(ref, S);
        [A, B, C, E] = ref{end, :};
        X = h.scale * A * khatri_rao(E, C, B).';
        data(j, 9) = data(j, 7) - 20 * log10(norm(X(:) - truth.channel(:)) / norm(truth.channel(:)));
    end
end
names = {'first_delete','last_delete','max_relative','swap_margin','db50','db90','db100','same_history','delta_db'};
D = [D array2table(data, 'VariableNames', names)];
writetable(D, fullfile(out, 'diagnostics.csv'))
end
