function verify_ls_init()
% 独立无噪外积、历史随机分支回归及遮挡候选全保留核验。
root = fileparts(fileparts(mfilename('fullpath')));
old = path;
restore = onCleanup(@() path(old));
addpath(fullfile(root, 'src'));
source = fullfile(root, 'results', '20261231_172003_234');
base = load(fullfile(source, 'scene1_trial01.mat'));
cfg = base.cfg;
rng(137, 'twister');
B = base.truth.B;
A = complex_normal(cfg.NU, cfg.L);
C = complex_normal(cfg.G, cfg.L);
D = complex_normal(cfg.K, cfg.L);
Y = zeros(size(base.Y));
for l = 1:cfg.L
    S(:, l) = kron(D(:, l), kron(C(:, l), A(:, l)));
    for g = 1:cfg.G
        for k = 1:cfg.K
            Y(:, :, g, k) = Y(:, :, g, k) + A(:, l) * B(:, l).' * C(g, l) * D(k, l);
        end
    end
end
h = norm(Y(:)) / sqrt(numel(Y));
U = reshape(permute(Y, [2 1 3 4]), cfg.NB, []);
[Ma, Mc, Md, info] = init_known_B_ls(Y / h, B);
relative = @(x, y) norm(x(:) - y(:)) / norm(y(:));
test = [relative(U, B * S.') relative(info.components, S.' / h)];
for l = 1:cfg.L
    T = reshape(S(:, l) / h, cfg.NU, cfg.G, cfg.K);
    directions = {A(:, l), C(:, l), D(:, l)};
    estimate = {Ma(:, l), Mc(:, l), Md(:, l)};
    for f = 1:3
        x = directions{f};
        y = estimate{f};
        angles(l, f) = abs(1 - abs(x' * y) / (norm(x) * norm(y)));
    end
    % 对解混行独立重算单位方向并检查复尺度及外积。
    W = reshape(info.components(l, :), size(T));
    for f = 1:3
        order = [f setdiff(1:3, f)];
        [Q, ~, ~] = svd(reshape(permute(W, order), size(W, f), []), 'econ');
        unit{f} = Q(:, 1);
    end
    q = kron(unit{3}, kron(unit{2}, unit{1}));
    alpha = q' * W(:);
    x = kron(Md(:, l), kron(Mc(:, l), Ma(:, l)));
    checks(l, :) = [relative(info.alpha(l), alpha) relative(x, alpha * q) relative(x, T) ...
        max(abs(cellfun(@norm, estimate) - abs(alpha)^(1 / 3)))];
end
X = h * Ma * khatri_rao(Md, Mc, B).';
test = [test max(angles(:)) max(checks, [], 1) relative(X, Y)];
disp(test)
assert(max(test) < 1e-12)

%% 核对全部文件、历史检查点和抽样顺序
csv = readtable(fullfile(source, 'samples.csv'));
for scene = 1:3
    for trial = 1:10
        b = load(fullfile(source, sprintf('scene%d_trial%02d.mat', scene, trial)));
        assert(isequal(size(b.Y), [8 8 8 30]) && b.cfg.max_iter == 500)
        rows = csv(csv.Scene == scene & csv.Trial == trial, :);
        for g = 1:2
            assert(isequal(rows.Rank(rows.Group == g), b.histories{g}.rank(b.steps)))
        end
    end
end
rng(base.stream);
[~, ~, ~, ~, H, F] = vbcp_known_B(base.Y, cfg);
after = rng;
assert(isequaln(H, base.histories{2}) && isequaln(F(base.steps, :), base.factors{2}))
rng(base.stream);
for n = [cfg.NU cfg.G cfg.K]
    complex_normal(n, cfg.L);
end
assert(isequal(after, rng))
% 仅回归一轮，删除真实状态与 UE 位置，再验证全部候选及尺度。
cfg = rmfield(b.cfg, {'ue_position','path_status'});
cfg.max_iter = 1;
[~, ~, ~, ~, H, ~, info] = vbcp_known_B(b.Y, cfg, @init_known_B_ls);
assert(isequal(H.column_ids, 1:5) && size(info.components, 1) == 5)
assert(H.scale == norm(b.Y(:)) / sqrt(numel(b.Y)))
assert(relative(info.components, B \ reshape(permute(b.Y / H.scale, [2 1 3 4]), 8, [])) < 1e-12)
disp('LS checks and random regression passed')
end
