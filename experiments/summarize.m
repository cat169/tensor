function summarize(runs,c,folder)
% 先平均线性误差，再转换为 dB；秩统计仅 C 用于未知秩评价。
N=numel(runs);
q=cat(3,runs.metrics);
v=reshape([q.v],3,c.alg.rounds,N);
rank=reshape([q.Rhat],size(v));
db=10*log10(mean(v,3));
R=reshape(rank(:,end,:),3,N);
E=mean(reshape([q(:,end,:).err],4,3,N),3).';
T=array2table([db(:,end) mean(R<c.rank,2) mean(R==c.rank,2) mean(R>c.rank,2) E],...
    'VariableNames',{'NMSE','Low','Equal','High','UE','BS','RIS','Delay'},'RowNames',{'A','B','C'});
disp(T)
writetable(T,fullfile(folder,'summary.csv'),'WriteRowNames',true);
bad=find(arrayfun(@(r) any(r.bad(:)),runs));
mismatch=find(~[runs.same]);
ratio=zeros(N,c.alg.rounds);
for m=1:N
    for i=1:c.alg.rounds
        p=runs(m).states{2,i}.lambda_mean;
        ratio(m,i)=max(p)/min(p);
    end
end
fid=fopen(fullfile(folder,'analysis.txt'),'w','n','UTF-8');
fprintf(fid,'配对次数 %d，C 正确率 %.2f%%。B 从剪枝检查轮起最大精度比 %.8g，门限 %g。\n', ...
    N,100*T.Equal(3),max(ratio(:,c.alg.start:end),[],'all'),c.alg.threshold);
fprintf(fid,'速率异常编号 %s，剪枝前轨迹不一致编号 %s。\n',mat2str(bad),mat2str(mismatch));
fclose(fid);
disp(fileread(fullfile(folder,'analysis.txt')))
fig=figure('Visible','off');
subplot(2,1,1); plot(db.'); ylabel('NMSE (dB)'); legend('A','B','C'); grid on
subplot(2,1,2); plot(mean(rank,3).'); ylabel('Mean rank'); xlabel('Iteration'); grid on
print(fig,fullfile(folder,'curves.png'),'-dpng');
close(fig)
end
