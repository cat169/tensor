function [v,e,extra] = oracle_score(s,scale,t,ris,withLoS)
% 统一以五条 RIS 的物理张量为分母。B 先联合匹配六条，取五条反射对应列。
[~,e,col]=score(s,t);
X=scale*(s.MA*kr(s.MD,s.MC,s.MB).');
target=ris.H(:);
ratio=@(x) norm(target-x(:))^2/norm(target)^2;
extra=[];
if withLoS
    e=e(2:end,:);
    [~,~,candidate]=los_eta(s.MC);
    % 两种删列仅用于离线评价，不把残差送回算法。虚拟列对应零贡献。
    etaX=without_column(s,scale,candidate);
    extra=[ratio(X) ratio(etaX) candidate==col(1)];
    X=without_column(s,scale,col(1));
end
v=ratio(X);
end

function X=without_column(s,scale,j)
% 按当前列号移除；唯一列被移除时矩阵乘积自然为零。
keep=(1:s.P)~=j;
X=scale*(s.MA(:,keep)*kr(s.MD(:,keep),s.MC(:,keep),s.MB(:,keep)).');
end
