function audit_energy(out)
% 核对列范数能量与显式秩一重构，逐事件列出下溢和非零回升。
addpath('src')
load(fullfile(out, 'settings.mat'), 'T')
events = table();
largest = 0;
for j = 1:height(T)
    load(fullfile(out, sprintf('energy_%03d_B.mat', j)), 'z')
    load(fullfile(out, sprintf('trial_%03d.mat', j)), 'S', 'info')
    for t = [1 2 51 91 101]
        F = info.factors;
        if t > 1
            F = S(t - 1, :);
        end
        X = khatri_rao(F{4}, F{3}, F{2});
        for l = 1:5
            e = norm(F{1}(:, l) * X(:, l).', 'fro')^2;
            largest = max(largest, abs(e - z.energy(t, l)) / max(z.energy(t, :)));
        end
    end
    bounce = [false(1, 5); z.live_db(1:end - 1, :) <= -120 & z.live_db(2:end, :) > -120];
    physical = z.physical == 0 & ~z.zero;
    [t, l] = find(z.underflow | physical | bounce);
    if ~isempty(t)
        idx = sub2ind(size(z.energy), t, l);
        q = repmat(T(j, 1:4), numel(t), 1);
        q.iteration = t - 1;
        q.ris_id = l;
        q.underflow = z.underflow(idx);
        q.physical_underflow = physical(idx);
        q.rebound = bounce(idx);
        q.eta_db = z.eta_db(idx);
        q.relative = z.relative(idx);
        events = [events; q];
    end
end
assert(largest < 1e-12)
fprintf('Max scaled error %.12g\n', largest)
writetable(events, fullfile(out, 'events.csv'))
end
