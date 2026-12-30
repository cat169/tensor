function check_batch(folder)
% 从已保存的原始结果按组检查均值归零时间、配对与剪枝，不重新抽样。
load(fullfile(folder,'raw.mat'),'runs');
fprintf('N=%d, SNR=%.4f dB, paired=%d\n',numel(runs),mean(arrayfun(@(r) r.truth.snr,runs)),sum([runs.same]));
for g=1:3
    states=vertcat(runs.states);
    states=states(g:3:end,:);
    zero=cellfun(@(s) ~any([s.MA;s.MB;s.MC;s.MD],'all'),states);
    byThird=zero(:,3);
    fprintf('%c: zero by round %d: %d/%d, final zero: %d, deleted: %d\n',...
        64+g,3,sum(byThird),numel(runs),...
        sum(zero(:,end)),sum(cellfun(@(s) numel(s.deleted),states),'all'));
end
end
