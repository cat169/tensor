# 多 RIS 四阶张量定位

MATLAB R2022a 和 Optimization Toolbox。在仓库根目录运行自检和一次完整试验。

~~~matlab
addpath('experiments')
verify_algorithm()
[cfg, sim] = config();
sim.num_trials = 1;
out = main(cfg, sim);
~~~

默认 5 条路径全部存在、30 dB、100 次。多场景配对试验可另行设置。

~~~matlab
[cfg, sim] = config();
sim.path_status = [1 1 1 1 1; 0 1 1 1 1; 1 1 1 1 0; 1 0 0 0 1; 0 1 1 1 0];
sim.snr_db = -10:10:30;
sim.num_trials = 5;
out = main(cfg, sim);
~~~

每行一个场景，至少一条路径存在。各条件复用试验种子。生成器只生成反射路径，随机序列与含直达候选的版本不同。固定 B 要求基站响应列满秩。仿真真值只传给生成与评价。

- [系统模型](docs/01-system-model.md) 与 [固定 B 分解](docs/02-vbcp.md)
- [MUSIC 与复增益](docs/03-music.md)
- [信道 CRB](docs/04-channel-crb.md) 与 [三维定位](docs/05-position.md)

truth 和 est 按物理编号保存 active、active_ids、tau（秒）、phi_u、phi_x、phi_z（弧度）、rho 和标量 noise_var。active_ids 仅含有效编号，其余路径参数长度为 L，未激活项为 NaN。est.valid 标记提取成功的列。

results 下每批独立保存配置、逐样本 MAT、samples.csv、summary.csv 和 comparison.png。文件名 snr 编号是配置中的序号。位置列顺序为 Geometry、NLS、FIM-WNLS。退出标志对应两个优化方法。crb 各列按 truth.active_ids 排列，四行分别是秒制时延和三个相位的方差下界。NMSE 先线性平均后转 dB。结果默认不进入版本控制。
