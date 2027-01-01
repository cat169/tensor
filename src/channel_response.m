function [S, D] = channel_response(params, Omega, cfg)
% 输入按物理编号排列的参数，输出检出路径响应及可选的单位增益导数。
% 每径参数依次为总距离(m)、UE、RIS x、RIS z 相位(rad)。
ids = params.active_ids;
R = numel(ids);
N = cfg.NU * cfg.NB * cfg.G * cfg.K;
S = complex(zeros(N, R));
if nargout == 2
    D = complex(zeros(N, 4 * R));
end
scale = 2 * pi * cfg.spacing / cfg.wavelength;
u = (0:cfg.NU - 1).';
x = (0:cfg.Nx - 1).';
z = (0:cfg.Nz - 1).';
f = -2i * pi * cfg.delta_f * (0:cfg.K - 1).' / cfg.c;

%% 按 MATLAB 列优先顺序构造各径响应及单位增益导数
for i = 1:R
    l = ids(i);
    offset = cfg.ris_positions(:, l) - cfg.bs_position;
    B = exp(1i * (0:cfg.NB - 1).' * scale * offset(2) / norm(offset));
    A = exp(1i * u * params.phi_u(l));
    ax = exp(1i * x * params.phi_x(l));
    az = exp(1i * z * params.phi_z(l));
    d = exp(f * (cfg.c * params.tau(l)));
    W = Omega(:, :, l).';
    b = W * kron(az, ax);
    bx = W * kron(az, 1i * x .* ax);
    bz = W * kron(1i * z .* az, ax);
    response = @(v, w, a) kron(v, kron(w, kron(B, a)));
    S(:, i) = response(d, b, A);
    if nargout == 1
        continue
    end
    k = 4 * (i - 1);
    D(:, k + 1) = response(f .* d, b, A);
    D(:, k + 2) = response(d, b, 1i * u .* A);
    D(:, k + 3) = response(d, bx, A);
    D(:, k + 4) = response(d, bz, A);
end

end
