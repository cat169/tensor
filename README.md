# 多 RIS 四阶贝叶斯张量分解

本分支只包含下行信号生成和 VBCP。旧实验、检验脚本与统计报告可在基准提交 [dc7945e](https://github.com/cat169/tensor/tree/dc7945e03f7a6e915ed0471952a97197c220549f) 查阅。

在 MATLAB R2022a 中切换到 tensor 根目录，先运行单次实验。

```matlab
results_dir = main(1);
sample = load(fullfile(results_dir, 'trial_001.mat'));
sample.history.rank(end)
10 * log10(sample.nmse)
```

运行 `main()` 按 [config.m](config.m) 的设置重复 100 次。默认使用 8 根收发天线、5 个 5×5 RIS、8 次配置和 30 个子载波。LoS 关闭，5 条反射路径全部存在，整体 SNR 为 30 dB。本分支默认执行[固定 B 的方案 A](docs/vbcp-known-B.md)，按 RIS 数初始化 5 列，迭代 2000 轮。仅适用于无 LoS 或已分离 LoS 的输入，当前入口不做分离。cfg.initial_rank 仅供原版使用。sample.B 为已知保留列，sample.ris_detected 为原始编号顺序的检测结果。

| 位置 | 用途 |
|---|---|
| main.m、config.m | 实验入口和扁平配置 |
| src/generate_signal.m | 几何、反射配置、双跳增益、导频和噪声 |
| src/vbcp_known_B.m | 固定 B，更新 A、C、D 及精度，按 RIS 编号剪枝 |
| src/vbcp.m | 原版对照， 归一化、初始化、顺序更新与剪枝 |
| src/complex_normal.m、src/khatri_rao.m | 信号与推断共用的复高斯采样、推断与重构共用的列积 |
| experiments/ | 运行 verify_known_B 核验固定因子与更新公式（先将 experiments 加入路径） |
| results/ | 每次运行按时间新建目录，MAT 数据不提交 |
| docs/ | [公式与字段说明](docs/model-and-vbcp.md) |

每次运行保存配置及逐样本观测、真值、反射权重、最终因子、迭代记录和线性 NMSE。历史 MAT 文件仍使用旧版字段，请用旧分支读取。新代码无需加载任何历史结果。
