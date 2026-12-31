function cfg = config()
% 集中设置系统、场景与推断参数。坐标单位为米，每列表示一个位置。

%% 阵列和 OFDM
cfg.NB = 8;                         % 基站 ULA，沿 y 轴
cfg.NU = 8;                         % 用户 ULA，沿 y 轴
cfg.Nx = 5;                         % RIS 平行于 xOz 平面
cfg.Nz = 5;
cfg.NR = cfg.Nx * cfg.Nz;
cfg.G = 8;                          % 反射配置数
cfg.K = 30;                         % 子载波数
cfg.T = cfg.NB;                     % 正交导频长度

cfg.bandwidth = 40e6;               % Hz
cfg.delta_f = cfg.bandwidth / cfg.K;
cfg.wavelength = 10.7e-3;
cfg.spacing = cfg.wavelength / 2;
cfg.c = 3e8;                        % 光速，m/s

%% 几何与路径损耗
cfg.bs_position = [50; -2; 10];
cfg.ue_position = [-50; -6; 1.5];
cfg.ris_positions = [
    -23,  23,  33,  49, -40
      5,  13,  19,  19,  10
      5,   6,   4,   7,   5
];

cfg.L = size(cfg.ris_positions, 2);
cfg.path_status = [0 1 1 1 1 1];   % LoS 在首位，其余按 RIS 编号排列
cfg.beta_0 = 10^(-15 / 10);         % 参考距离 1 m 处的功率增益
cfg.pathloss_exp = 2.5;

%% 变分推断
cfg.initial_rank = 6;               % 候选列数，独立于路径存在状态
cfg.max_iter = 100;
cfg.energy_threshold = 1e-6;       % 末轮相对重构功率门限，暂定 -60 dB
cfg.prior_shape = 1e-6;             % 共享精度 Gamma 先验的形状与速率
cfg.prior_rate = 1e-6;
cfg.initial_shared_rate = 1e-6;     % 两个后验速率的初值
cfg.initial_noise_rate = 1e-6;

%% 仅供历史算法使用，正式算法不读取剪枝设置
cfg.prune_enable = false;
cfg.prune_start = 5;
cfg.prune_threshold = 1000;         % 相对于最小共享精度的倍数
cfg.prune_patience = 3;             % 连续超限轮数

%% 逐列 MUSIC，时间搜索用 ns，输出用 s
cfg.music_phase_step = 0.01;
cfg.music_delay_step_ns = 1;
cfg.music_phase_tol = 1e-8;
cfg.music_delay_tol_ns = 1e-6;
cfg.music_disk_step = 0.02;
cfg.music_peaks = 3;

%% 蒙特卡洛实验
cfg.snr_db = 30;                    % 预处理后整体观测的目标信噪比
cfg.num_trials = 100;
cfg.random_seed = 20261230;
end
