function check_known_pair(folder)
% 在两条近相关路径同时存在时核对三个未知因子是否更接近对方。
load(fullfile(folder, 'index.mat'), 'steps');
k = 0;
for scene = [1 3]
    for trial = 1:10
        name = sprintf('scene%d_trial%02d.mat', scene, trial);
        load(fullfile(folder, name), 'truth', 'histories', 'factors');
        expected = {truth.A, truth.C, truth.D};
        ids = histories{2}.column_ids;
        for l = [1 5]
            j = find(ids == l);
            if any(j)
                k = k + 1;
                actual = factors{2}(numel(steps), [1 3 4]);
                for f = 1:3
                    y = actual{f}(:, j);
                    X = expected{f}(:, [1 end]);
                    d = vecnorm(X) * norm(y);
                    z = abs(y' * X);
                    z(d > 0) = z(d > 0) ./ d(d > 0);
                    rho(f, :) = z;
                end
                pairs(k, :) = [scene trial l rho(:, 1).' rho(:, 2).'];
            end
        end
    end
end
T = array2table(pairs, 'VariableNames', {'Scene','Trial','ID','A1','C1','D1','A5','C5','D5'});
writetable(T, fullfile(folder, 'pair15.csv'));
disp(T(T.Trial <= 2, :))
end
