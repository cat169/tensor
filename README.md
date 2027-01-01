# 多 RIS 四阶张量定位

MATLAB R2022a，Optimization Toolbox 和 Parallel Computing Toolbox。正式实验只运行 FIM-WNLS，函数内部计算几何初值和联合信息矩阵。

## 先做短测

~~~matlab
addpath('experiments')
verify_algorithm()
[cfg, sim] = config();
sim.snr_db = [-15 20];
sim.num_trials = 2;
out = main(cfg, sim);
~~~

## 正式批次

~~~matlab
[cfg, sim] = config();
out = main(cfg, sim);
~~~

默认 S1 全存在，S2 仅 RIS 1、3、5 存在。每场景从 −15 到 20 dB，步长 5 dB，每格 500 次，共 8000 次。外层逐条件保存，内层 parfor。每个 trial 单独设置 twister 种子并生成随机 RIS 配置、增益相位及噪声。跨条件复用相同 trial 种子以配对，不能视作 8000 个独立种子。每次按当前场景有效路径叠加后的信道平均功率设置总 SNR，遮挡前后噪声功率可以不同。

- [系统模型](docs/01-system-model.md) 与 [固定 B 分解](docs/02-vbcp.md)
- [MUSIC 与复增益](docs/03-music.md)
- [信道 CRB](docs/04-channel-crb.md) 与 [三维定位](docs/05-position.md)

truth 和 est 按物理编号保存 active、active_ids、tau（秒）、phi_u、phi_x、phi_z（弧度）、rho 和标量 noise_var。active_ids 仅含有效编号，其余路径参数长度为 L，未激活项为 NaN。est.valid 标记提取成功的列。

## 保存与评价

每组 MAT 包含 cfg、condition、version_id、trials 和 summary。批次保存 source 源码副本。反射配置、完整信道、Y 和后验因子不保存。重放时使用同一代码与 MATLAB 版本，在调用 generate_signal(cfg, condition) 前执行 rng(trials(i).seed, 'twister')。

- summary.csv 按场景和 SNR 汇总，完整运行产生 16 行。独立重绘可在根目录执行 addpath('src') 后调用 plot_results(out)。
- 状态全对率按样本统计，漏检和虚警分别按真实存在和不存在的候选数量统计。全存在组虚警率为 NaN。NMSE 在线性域平均后转 dB。
- channel_error 与 channel_crb 各列按物理编号排列，行顺序为秒制时延、UE、RIS x、RIS z。只在正确检出且参数有效的路径上汇总误差与对应下界，先平均平方误差或方差下界，再开方。时延绘图转换为 ns。保留周期折返相位误差和未折返的 direction_error。
- 位置 RMSE 使用全部有限输出，包括路径判错和退出标志非正的返回点。单列失败率及非正退出数。correct_rmse_m 仅统计状态全对且位置有效的样本。PEB 对所有真实场景取均方根。
- 模块计时以毫秒计，music_ls_ms 含联合增益拟合，wnls_ms 含几何初值与估计 FIM，bounds_ms 为离线理论界计算。elapsed_s 是并行循环的墙钟时间。
