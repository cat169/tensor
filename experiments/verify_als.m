function verify_als()
% 无输入。验证复数展开、无噪声恢复、正交等价与目标单调性。
addpath('src')
previous = rng;
restore_rng = onCleanup(@() rng(previous));
rng(20261231, 'twister')
draw = @(m,n) randn(m,n) + 1i * randn(m,n);
A = draw(4, 5);
C = draw(6, 5);
D = draw(9, 5);
[Q, ~] = qr(draw(8, 5), 0);
for orthogonal = [false true]
    B = sqrt(8) * Q;
    if ~orthogonal
        B(:, 5) = 0.9654 * B(:, 1) + sqrt(1 - 0.9654^2) * B(:, 5);
    end
    % 独立按元素外积合成，不依赖展开函数。
    Y = zeros(4, 8, 6, 9);
    for l = 1:5
        term = A(:, l) .* B(:, l).' .* reshape(C(:, l), 1, 1, []) .* reshape(D(:, l), 1, 1, 1, []);
        Y = Y + term;
    end
    reference = {A, B, C, D};
    for noise = [0 1]
        X = Y + noise * reshape(draw(numel(Y), 1), size(Y));
        [~, ~, ~, info] = init_known_B_ls(X, B);
        I = [info.factors; als_independent(X, info, 5)];
        J = [info.factors; als_joint_known_B(X, info, 5)];
        for t = 1:size(I, 1)
            Ti = khatri_rao(I{t, 4}, I{t, 3}, I{t, 1}).';
            Tj = khatri_rao(J{t, 4}, J{t, 3}, J{t, 1}).';
            XB = reshape(permute(X, [2 1 3 4]), 8, []);
            fi(t) = norm(info.components - Ti, 'fro') / norm(info.components, 'fro');
            fj(t) = norm(XB - B * Tj, 'fro') / norm(XB, 'fro');
            if noise == 0
                assert(norm(XB - B * Ti, 'fro') < 1e-10 * norm(XB, 'fro'))
                assert(fj(t) < 1e-10)
                for f = [1 3 4]
                    for M = {I{t, f}, J{t, f}}
                        U = reference{f} ./ vecnorm(reference{f});
                        V = M{1} ./ vecnorm(M{1});
                        assert(max(abs(1 - abs(sum(conj(U) .* V, 1)))) < 1e-10)
                    end
                end
            end
            if orthogonal
                assert(norm(Ti - Tj, 'fro') < 1e-10 * norm(Ti, 'fro'))
            end
        end
        assert(all(diff(fi) <= 1e-10))
        assert(all(diff(fj) <= 1e-10))
    end
end
disp('ALS 数值自检通过')
end
