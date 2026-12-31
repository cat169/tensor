# 信号模型与变分迭代

## 信号和索引

观测维度依次为 UE、BS、RIS 配置、子载波。位置按列存放，距离用米，时延用秒，空间相位用弧度。候选路径编号 0 为直达，其余为 RIS 编号。MATLAB 使用第 l+1 列访问第 l 条物理路径。估计分量的初始编号只是列号，不代表路径身份。

令 $a_N(v)=[e^{jnv}]_{n=0}^{N-1}$。收发 ULA 均沿 y 轴，方向分别从收发端指向路径另一端。RIS 复合相位取从 RIS 指向 BS 和 UE 的两个单位向量之和在 x、z 轴上的投影，乘以 $2\pi d/\lambda$。配置响应及信道为

$$
C_{:,l}=\Omega_l^{\mathsf T}(a_z\otimes a_x),\quad C_{:,0}=\mathbf 1_G,
$$

$$
H_{g,k}=\sum_l s_l\rho_l C_{g,l}e^{-j2\pi k\Delta f\tau_l}a_{U,l}a_{B,l}^{\mathsf T}.
$$

单跳增益幅度为 $\sqrt{\beta_0}d_{\rm link}^{-\alpha/2}$，距离按 1 m 归一化。反射路径用两段复增益的乘积。未归一化导频满足 $XX^{\mathrm H}=TI$。预处理后噪声方差按整体无噪声信道平均功率除以线性 SNR 设定，预处理前乘 T，仅生成一次噪声。

truth.phi_u、phi_b、tau、rho 包含全部候选，phi_x 和 phi_z 仅按 RIS 编号记录复合相位。truth.A 到 truth.D 按 truth.path_ids 记录有效路径，复增益并入 A。

## 四个因子与精度

$s=\|Y\|_F/\sqrt{N_U N_B G K}$，推断用 $Y/s$。下式中 $Y_F$ 表示归一化观测沿模式 F 展开，其他维度按原顺序排列。初始均值为独立单位方差复高斯，协方差为单位阵。

| 模式 | 设计矩阵的 Khatri–Rao 积顺序 | 行数 |
|---|---|---|
| A | D、C、B | NU |
| B | D、C、A | NB |
| C | D、B、A | G |
| D | C、B、A | K |

记 $Z_F$ 为表中三个均值的列积，$G_{Z_F}$ 为对应二阶矩的逐元素乘积。逐块读取最新可用值：

$$
\Sigma_F=(\gamma G_{Z_F}+\operatorname{diag}(\lambda))^{-1},\quad
M_F=\gamma Y_F\overline{Z_F}\Sigma_F^{\mathsf T},\quad
G_F=M_F^{\mathrm H}M_F+n_F\Sigma_F^{\mathsf T}.
$$

共享精度为 $\lambda_r=(c_0+\sum_F n_F)/(d_0+\sum_F[G_F]_{rr})$。噪声精度使用四个最新二阶矩和重新计算的 $Z_A$：

$$
\gamma=\frac{N_U N_B G K}{\|Y_A\|_F^2-2\Re\operatorname{tr}(Z_A^{\mathsf T}Y_A^{\mathrm H}M_A)+\Re\sum_{i,j}[G_A\circ G_B\circ G_C\circ G_D]_{ij}}.
$$

这里 $\circ$ 表示逐元素乘积。默认从第 5 轮检查 $\lambda_r/\min_j\lambda_j>1000$，连续 3 轮满足才删除，未达标则计数清零。

## 结果尺度

- 返回均值保持归一化尺度。原尺度第一模式重构为 $sM_A Z_A^{\mathsf T}$，这里的列积使用剪枝后的最终因子。
- history.scale 为 s，history.noise_precision 已换算为原尺度 $\gamma/s^2$。history.rank 为逐轮保留列数。
- history.shared_precision 按初始列号存储，删除后填 NaN。history.deleted_ids 记录当轮删除列，history.column_ids 给出最终列对应的初始编号。仅保存最终均值和逐轮摘要，不保存每轮完整后验。
- 每个样本 nmse 是线性平方误差比。跨样本先求线性均值再转 dB。
