function s = update_gamma(U,s)
% 式 285–288，第一展开配合新 B、C、D，期望能量含交叉项。
Z=kr(s.MD,s.MC,s.MB);
H=s.GA.*s.GB.*s.GC.*s.GD;
s.f=norm(U,'fro')^2-2*real(trace(Z.'*(U'*s.MA)))+real(sum(H(:)));
s.gamma_mean=numel(U)/s.f;
end
