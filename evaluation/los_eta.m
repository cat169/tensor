function [eta,peak,candidate] = los_eta(MC)
% 仅用 G×P 配置均值判别，零列不参与竞争；无候选时所有门限均判无。
G=size(MC,1);
eta=nan(1,size(MC,2));
peak=-Inf;
candidate=0;
for j=1:size(MC,2)
    x=MC(:,j);
    if any(x)
        % 与 |sum(x)|²/(G*sum(|x|²)) 等价，先求比再平方避免极小列下溢。
        eta(j)=(abs(sum(x))/norm(x))^2/G;
        if eta(j)>peak
            peak=eta(j);
            candidate=j;
        end
    end
end
end
