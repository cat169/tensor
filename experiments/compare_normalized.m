function compare_normalized(base,normalized,c,folder)
% 逐轮按原始列号统计后验能量，已删除或不存在的列用 NaN 标记。
N=numel(base);
names={'raw','rms'};
groups='ABC';
summary=cell(6,16);
trace=zeros(6*N*c.alg.rounds,6+c.Rmax);
k=0;
for mode=1:2
    if mode==1
        runs=base;
    else
        runs=normalized;
    end
    for g=1:3
        v=zeros(N,1); E=zeros(N,4); R=zeros(N,1);
        zero=false(N,c.alg.rounds);
        for m=1:N
            q=runs(m).metrics(g,end);
            R(m)=q.Rhat; v(m)=q.v; E(m,:)=q.err;
            for i=1:c.alg.rounds
                s=runs(m).states{g,i};
                zero(m,i)=~any([s.MA;s.MB;s.MC;s.MD],'all');
                energy=nan(1,c.Rmax);
                energy(s.ids)=s.energy;
                k=k+1;
                trace(k,:)=[mode g m i max(s.lambda_mean)/min(s.lambda_mean) numel(s.deleted) energy];
            end
        end
        summary{(mode-1)*3+g,1}=names{mode};
        summary((mode-1)*3+g,2:end)=[{groups(g)},num2cell([N mean(any(zero,2)) ...
            10*log10(mean(v)) mean(E,1) mean(R==c.rank) sum(R==(1:c.Rmax),1)])];
    end
end
T=cell2table(summary,'VariableNames',{'Mode','Group','N','Zero','NMSE_dB','UE','BS','RIS','Delay','Correct','R1','R2','R3','R4','R5','R6'});
disp(T)
writetable(T,fullfile(folder,'summary.csv'));
D=array2table(trace,'VariableNames',{'Mode','Group','Trial','Round','Ratio','Deleted','E1','E2','E3','E4','E5','E6'});
D.Mode=reshape(names(D.Mode),[],1);
D.Group=reshape(groups(D.Group),[],1);
writetable(D,fullfile(folder,'trace.csv'));
disp(find(~[normalized.same]))
disp(find(arrayfun(@(r) any(r.bad(:)),normalized)))
end
