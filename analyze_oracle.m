function analyze_oracle(folder)
% 只读历史 A/B，按共同样本号核对信道、初始化及标准化噪声。
timer=tic;
root=fileparts(mfilename('fullpath'));
old=path;
restore=onCleanup(@() path(old));
addpath(fullfile(root,'evaluation'),fullfile(root,'utils'));
load(fullfile(folder,'index.mat'),'source','c','seconds','elapsed');
ref=fullfile(root,'results','20261231_140408_957');
cols=readtable(fullfile(root,'docs','los','columns.csv'));
high=unique(cols.Trial(cols.Present==1 & cols.Path>0 & cols.Eta>=0.99));
steps=[100 300 500 1000 1500 2000];
k=0; j=0; u=0;
for m=1:c.trials
    file=sprintf('trial%03d.mat',m);
    A=load(fullfile(ref,file),'r');
    B=load(fullfile(source,file),'r');
    load(fullfile(folder,file),'o');
    a=A.r; b=B.r;
    noiseA=a.Y-a.truth.H;
    noiseDiff=norm(noiseA(:)/norm(noiseA(:))-o.noise(:)/norm(o.noise(:)));
    risDiff=norm(a.truth.H(:)-o.truth.H(:))/norm(o.truth.H(:));
    rankB=b.states{end}.P;
    flags=[ismember(m,high) rankB<c.rank];
    pruning=find(cellfun(@(s) numel(s.deleted)>0,o.states(2,:)));
    first=NaN;
    if any(pruning)
        first=pruning(1);
    end
    diagRows(m,:)=[m flags rankB first b.truth.snr a.truth.snr o.snr o.noisePower ...
        o.residual o.noiseError noiseDiff risDiff isequal(a.initial,b.initial,o.initial) ...
        any(o.bad(1,:)) any(o.bad(2,:))];
    for i=steps
        states={a.states{2,i},b.states{i},o.states{1,i},o.states{2,i}};
        scales=[a.scale b.scale o.scale o.scale];
        truths={o.truth,b.truth,o.truth,o.truth};
        for g=1:4
            s=states{g};
            [v,e,extra]=oracle_score(s,scales(g),truths{g},o.truth,g==2);
            if g==2
                u=u+1;
                bRows(u,:)=[m i flags v extra];
            end
            k=k+1;
            rows(k,:)=[m g i flags v 10*log10(v) mean(e,1) s.P c.L+(g==2) ...
                max(s.lambda_mean)/min(s.lambda_mean)];
            if i==steps(end)
                for l=1:c.L
                    j=j+1;
                    power=o.power(l);
                    snr=o.pathSNR(l);
                    if g==1
                        snr=10*log10(power/mean(abs(noiseA(:)).^2));
                    end
                    pathRows(j,:)=[m g l e(l,:) power c.NB*power snr];
                end
            end
        end
    end
end
T=array2table(rows,'VariableNames',{'Trial','Group','Round','HighEta','UnderB','Linear','NMSE','UE','BS','RIS','Delay','Rank','Truth','Ratio'});
P=array2table(pathRows,'VariableNames',{'Trial','Group','Path','UE','BS','RIS','Delay','ChannelPower','RxPower','SNR'});
V=array2table(diagRows,'VariableNames',{'Trial','HighEta','UnderB','RankB','FirstD','TotalSNR','A_SNR','RIS_SNR','NoisePower','Identity','NoiseError','NoiseDirection','RISDiff','SameInit','BadC','BadD'});
L=array2table(bRows,'VariableNames',{'Trial','Round','HighEta','UnderB','MatchedLinear','RawLinear','EtaLinear','SameColumn'});
writetable(T,fullfile(folder,'samples.csv'));
writetable(P,fullfile(folder,'paths.csv'));
writetable(V,fullfile(folder,'checks.csv'));
writetable(L,fullfile(folder,'B_scores.csv'));
oracle_statistics(T,P,V,L,steps,folder);
writetable(array2table([elapsed sum(seconds,1) toc(timer)],'VariableNames',...
    {'Experiment','VB_C','VB_D','Analysis'}),fullfile(folder,'timing.csv'));
end
