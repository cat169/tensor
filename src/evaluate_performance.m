function row = evaluate_performance(trials, scene, condition)
% 输入一组配对试验，返回一行统计量。概率按真实候选数计算。
snr_db = condition.snr_db;
row = table(scene, snr_db);
row.count = numel(trials);
row.correct_rate = mean([trials.correct]);
row.missed = sum([trials.missed]);
row.false_alarm = sum([trials.false_alarm]);
row.miss_rate = row.missed / (row.count * nnz(condition.path_status));
% 全存在时分母为零，0/0 对应不适用。
row.false_alarm_rate = row.false_alarm / (row.count * nnz(~condition.path_status));
row.nmse_db = 10 * log10(mean([trials.nmse]));
row.invalid_paths = sum([trials.invalid_paths]);

%% 同一组正确检出且参数有效的路径，保留错峰及大误差
matched = [trials.matched];
errors = [trials.channel_error];
bounds = [trials.channel_crb];
units = [1e9; 1; 1; 1];
rmse = units .* sqrt(mean(errors(:, matched).^2, 2));
lower = units .* sqrt(mean(bounds(:, matched), 2));
row.matched_paths = nnz(matched);
row.delay_ns = rmse(1);
row.ue_rad = rmse(2);
row.x_rad = rmse(3);
row.z_rad = rmse(4);
row.delay_bound_ns = lower(1);
row.ue_bound_rad = lower(2);
row.x_bound_rad = lower(3);
row.z_bound_rad = lower(4);

%% 定位保留漏检或虚警后仍能输出的结果，单列无解与退出标志
error_m = [trials.error_m];
valid = isfinite(error_m);
correct = [trials.correct];
row.failed = nnz(~valid);
row.failure_rate = mean(~valid);
row.nonconverged = nnz([trials.exitflag] <= 0);
row.rmse_m = sqrt(mean(error_m(valid).^2));
row.correct_rmse_m = sqrt(mean(error_m(valid & correct).^2));
row.peb_m = sqrt(mean([trials.peb_m].^2));
row.generate_ms = mean([trials.generate_ms]);
row.vbcp_ms = mean([trials.vbcp_ms]);
row.music_ls_ms = mean([trials.music_ls_ms]);
row.wnls_ms = mean([trials.wnls_ms], 'omitnan');
row.bounds_ms = mean([trials.bounds_ms]);
end
