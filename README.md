# 多 RIS 四阶贝叶斯张量分解

本分支只包含下行信号生成和 VBCP。旧实验、检验脚本与统计报告可在基准提交 [dc7945e](https://github.com/cat169/tensor/tree/dc7945e03f7a6e915ed0471952a97197c220549f) 查阅。

在 MATLAB R2022a 中切换到 tensor 根目录，先运行单次实验。

```matlab
results_dir = main(1);
sample = load(fullfile(results_dir, 'trial_001.mat'));
sample.history.rank(end)
10 * log10(sample.nmse)
```

运行 `main()` 按 [config.m](config.m) 的设置重复 100 次。默认使用 8 根收发天线、5 个 5×5 RIS、8 次配置和 30 个子载波。LoS 关闭，5 条反射路径全部存在，整体 SNR 为 30 dB。初始 6 列，迭代 2000 轮。打开 LoS 时将 cfg.path_status 首位改成 1。不要直接将两个场景的总 SNR 当作单条反射路径的 SNR。

| 位置 | 用途 |
|---|---|
| main.m、config.m | 实验入口和扁平配置 |
| src/generate_signal.m | 几何、反射配置、双跳增益、导频和噪声 |
| src/vbcp.m | 归一化、初始化、顺序更新与剪枝 |
| src/complex_normal.m、src/khatri_rao.m | 信号与推断共用的复高斯采样、推断与重构共用的列积 |
| experiments/ | 预留给今后的核验脚本 |
| results/ | 每次运行按时间新建目录，MAT 数据不提交 |
| docs/ | [公式与字段说明](docs/model-and-vbcp.md) |

每次运行保存配置及逐样本观测、真值、反射权重、最终因子、迭代记录和线性 NMSE。历史 MAT 文件仍使用旧版字段，请用旧分支读取。新代码无需加载任何历史结果。
