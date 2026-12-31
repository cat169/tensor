# 多 RIS 四阶贝叶斯张量分解

当前正式入口完成下行信号生成、四阶 VBCP 分解、末轮路径判决和独立 MUSIC 参数提取。[逐路径 MUSIC 参数提取](docs/music-parameter-estimation.md) 的二维精化依赖 Optimization Toolbox 的 fmincon。旧实验、检验脚本与统计报告可在基准提交 [dc7945e](https://github.com/cat169/tensor/tree/dc7945e03f7a6e915ed0471952a97197c220549f) 查阅。

在 MATLAB R2022a 中切换到 tensor 根目录，先运行单次实验。

```matlab
results_dir = main(1);
sample = load(fullfile(results_dir, 'trial_001.mat'));
sample.history.estimated_rank
sample.params
10 * log10(sample.nmse)
```

运行 `main()` 按 [config.m](config.m) 的设置重复 100 次。默认使用 8 根收发天线、5 个 5×5 RIS、8 次配置和 30 个子载波。LoS 关闭，5 条反射路径全部存在，整体 SNR 为 30 dB。本分支默认执行[正式 Proposed](docs/proposed-vbcp.md)，固定 B，LS/HOSVD 初始化，保留 5 列迭代 100 轮，末轮按相对能量判决。仅适用于无 LoS 或已分离 LoS 的输入，当前入口不做分离。cfg.initial_rank 仅供原版使用。sample.B 包含全部候选列，sample.history.active_ids 为检出的物理编号，sample.ris_detected 为原始编号顺序的检测结果。

| 位置 | 用途 |
|---|---|
| main.m、config.m | 实验入口和扁平配置 |
| src/generate_signal.m | 几何、反射配置、双跳增益、导频和噪声 |
| src/vbcp_proposed.m、src/detect_paths.m | 正式分解及末轮判决 |
| src/estimate_parameters.m、src/estimate_ris_phase.m | UE 相位、级联时延与 RIS 二维复合空间相位 |
| src/vbcp_known_B.m | 固定 B，更新 A、C、D 及精度，可选按 RIS 编号剪枝，当前默认关闭 |
| src/vbcp.m | 原版对照，支持可选剪枝 |
| src/complex_normal.m、src/khatri_rao.m | 信号与推断共用的复高斯采样、推断与重构共用的列积 |
| experiments/ | 先将 experiments 加入路径，运行 verify_proposed 和 verify_path_boundaries 核验正式版及判决边界 |
| results/ | 每次运行按时间新建目录，MAT 数据不提交 |
| docs/ | [正式分解](docs/proposed-vbcp.md) · [回归记录](docs/proposed-vbcp-verification.md) · [MUSIC 推导](docs/music-parameter-estimation.md) |

每次运行保存配置及逐样本观测、真值、反射权重、最终因子、迭代记录和线性 NMSE。历史 MAT 文件仍使用旧版字段，请用旧分支读取。新代码无需加载任何历史结果。

### MUSIC 验证

在项目根目录执行下列命令。最后一条需要本地无硬剪枝历史批次的 settings.mat 和 125 份 trial 文件。输出指标及限制见[推导第 8 节](docs/music-parameter-estimation.md)。

~~~matlab
addpath('experiments')
verify_music
out = run_music_comparison();
~~~
