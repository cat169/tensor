function [Y, Omega, truth] = generate_signal(cfg, sim)
% 生成正交导频恢复后的 NU × NB × G × K 观测。
% Omega 为 NR × G × L 复反射权重。truth 仅用于离线评价。

%% 1. 按 RIS 物理编号计算两段距离
bs_offset = cfg.ris_positions - cfg.bs_position;
ue_offset = cfg.ris_positions - sim.ue_position;

bs_distance = vecnorm(bs_offset);
ue_distance = vecnorm(ue_offset);

bs_direction = bs_offset ./ bs_distance;
ue_direction = ue_offset ./ ue_distance;

%% 2. 收发 ULA 的空间相位
phase_scale = 2 * pi * cfg.spacing / cfg.wavelength;
phi_u = phase_scale * ue_direction(2, :);
phi_b = phase_scale * bs_direction(2, :);

A = steering_vector(cfg.NU, phi_u);
B = steering_vector(cfg.NB, phi_b);

%% 3. RIS 复合相位和配置响应
% 从 RIS 指向收发端的方向与上面两组方向相反。
ris_phase = -phase_scale * (bs_direction + ue_direction);
Omega = exp(2i * pi * rand(cfg.NR, cfg.G, cfg.L));

C = zeros(cfg.G, cfg.L);
for l = 1:cfg.L
    a_x = steering_vector(cfg.Nx, ris_phase(1, l));
    a_z = steering_vector(cfg.Nz, ris_phase(3, l));

    % x 下标变化最快，反射权重采用普通转置。
    C(:, l) = Omega(:, :, l).' * kron(a_z, a_x);
end

%% 4. 单跳与双跳复增益、传播时延
% 先生成所有候选路径，再施加遮挡，保持场景间随机样本配对。
rho = link_gain(bs_distance, cfg) .* link_gain(ue_distance, cfg);
tau = (bs_distance + ue_distance) / cfg.c;
D = steering_vector(cfg.K, -2 * pi * cfg.delta_f * tau);

%% 5. 合成无噪声信道，频率索引 k 对应物理子载波 k-1
H = zeros(cfg.NU, cfg.NB, cfg.G, cfg.K);
for k = 1:cfg.K
    for g = 1:cfg.G
        path_weights = sim.path_status .* rho .* C(g, :) .* D(k, :);
        H(:, :, g, k) = (A .* path_weights) * B.';
    end
end

%% 6. 未归一化 DFT 导频满足 X X^H = T I
pilot_phase = -2 * pi * (0:cfg.T-1) / cfg.T;
X = steering_vector(cfg.NB, pilot_phase);

% 只在原始接收信号中加噪。解扩后每元素噪声方差为 noise_variance。
noise_variance = sum(abs(H(:)).^2) / (numel(H) * 10^(sim.snr_db / 10));
noise = sqrt(cfg.T * noise_variance) * complex_normal(cfg.NU, cfg.T, cfg.G, cfg.K);

received = pagemtimes(H, X) + noise;
Y = pagemtimes(received, X') / cfg.T;

%% 7. 真值与估计值采用相同编号，遮挡路径无可观测参数
active = logical(sim.path_status);
truth.active = active;
truth.active_ids = find(active);
truth.tau = tau;
truth.phi_u = phi_u;
truth.phi_x = ris_phase(1, :);
truth.phi_z = ris_phase(3, :);
truth.rho = rho;
truth.tau(~active) = NaN;
truth.phi_u(~active) = NaN;
truth.phi_x(~active) = NaN;
truth.phi_z(~active) = NaN;
truth.rho(~active) = NaN;
truth.channel = H;
truth.noise_var = noise_variance;
end

function response = steering_vector(count, phase)
% 各列对应一个相位，阵元索引从零开始。
response = exp(1i * (0:count-1).' * phase);
end

function gain = link_gain(distance, cfg)
% 每段链路在一次试验内共享同一个随机相位。
amplitude = sqrt(cfg.beta_0) * distance.^(-cfg.pathloss_exp / 2);
gain = amplitude .* exp(2i * pi * rand(size(distance)));
end


function samples = complex_normal(varargin)
% 噪声采用单位方差圆对称复高斯采样。
samples = (randn(varargin{:}) + 1i * randn(varargin{:})) / sqrt(2);
end
