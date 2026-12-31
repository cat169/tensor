# 方案 A · 已知基站阵列因子的四阶变分贝叶斯 CP 分解

实现见 [vbcp_known_B.m](../src/vbcp_known_B.m)。输入是无直达路径或已完成直达路径分离的物理尺度观测。当前 main 使用无 LoS 仿真。本文只使用共享精度 ARD，不引入 Bernoulli 后验。

## 1. 已知几何与观测

BS 的 ULA 沿 y 轴，阵元间距为 $d$。对全部 $L$ 个候选 RIS，按配置中的位置列顺序构造

$$
\phi_l=\frac{2\pi d}{\lambda_{\rm wave}}
\frac{y_l-y_B}{\|\mathbf p_l-\mathbf p_B\|_2},
\qquad B_{j,l}=\exp(\mathrm i(j-1)\phi_l).
$$

取 $h=\|\mathcal Y_{\rm raw}\|_F/\sqrt N$，$N=N_U N_B G K$，以下 $\mathcal Y=\mathcal Y_{\rm raw}/h$。四维依次为 UE、BS、RIS 配置、子载波。用 $R$ 表示当前保留的列数，初始 $R=L$。在归一化尺度下

$$
\mathcal Y=\mathcal X+\mathcal N,\qquad
\mathcal X=\sum_{r=1}^R A_{:,r}\circ B_{:,r}\circ C_{:,r}\circ D_{:,r}.
$$

A、C、D 的行数分别为 $N_U,G,K$。物理模型中，A 列可吸收路径开关、复增益及归一化尺度，C 列为反射配置响应，D 列为频率响应。推断时三者均为无结构复矩阵，尺度可在这三列之间转移。B 保持单位模，不能从真值筛选列。相同或共线的 BS 响应无法仅靠 B 唯一区分身份。

## 2. 概率模型

给定 B，各元素噪声独立服从 $\mathcal{CN}(0,\gamma^{-1})$，似然为

$$
p(\mathcal Y\mid A,C,D,\gamma;B)=(\gamma/\pi)^N
\exp[-\gamma\|\mathcal Y-\mathcal X\|_F^2].
$$

对 $F\in\{A,C,D\}$，设行数为 $n_F$，各列独立，且同一 RIS 的三列共享精度

$$
F_{:,r}\mid\lambda_r\sim\mathcal{CN}(0,\lambda_r^{-1} I_{n_F}),
\quad \lambda_r\sim\mathrm{Ga}(a_0,b_0),\quad
\gamma\sim\mathrm{Ga}(c_0,d_0).
$$

Gamma 使用形状与速率。共享先验 $a_0=b_0=10^{-6}$，噪声更新沿用 $c_0,d_0\to0^+$ 极限。初始化速率与先验速率分别设置。联合分布为似然乘以上述先验，B 无先验、无后验更新。

令 $q=q(A)q(C)q(D)q(\boldsymbol\lambda)q(\gamma)$。逐块使用
$\log q^*(u)=\mathbb E_{-u}\log p(\mathcal Y,A,C,D,\boldsymbol\lambda,\gamma;B)+\mathrm{const}$。
下文 $\bar\gamma,\bar\lambda_r$ 为后验期望，$\Lambda=\mathrm{diag}(\bar{\boldsymbol\lambda})$。

## 3. 行后验与三个因子更新

用 $\odot$ 表示 Khatri–Rao 积，$\ast$ 表示逐元素积，星号上标表示逐元素共轭。展开时其余模式保持 MATLAB 原顺序。以 A 为例，

$$
Y_A=A Z_A^{\mathsf T}+N_A,\qquad Z_A=D\odot C\odot B.
$$

令 $y=Y_A(i,:)^{\mathsf T}$，$a=A(i,:)^{\mathsf T}$。展开似然平方项，加上行先验，保留含 a 的项，

$$
\log q^*(a)=-a^{\mathsf H}(\bar\gamma\,\mathbb E[Z_A^{\mathsf H}Z_A]+\Lambda)a
+2\mathrm{Re}\{a^{\mathsf H}\bar\gamma\,\mathbb E[Z_A]^{\mathsf H}y\}+\mathrm{const}.
$$

配方得到独立复高斯行后验。令 $M_F=\mathbb E[F]$，行转置向量的协方差为 $\Sigma_F$，则

$$
G_F=\mathbb E[F^{\mathsf H}F]=M_F^{\mathsf H}M_F+n_F\Sigma_F^{\mathsf T},
\qquad G_B=B^{\mathsf H}B.
$$

对每对列，Khatri–Rao 积的列内积等于各因子对应列内积的乘积。结合平均场独立性得到下表。代码中的 Z 变量存放设计矩阵的均值。

| 更新顺序 | 展开模式 | $\bar Z_F$ | $H_F=\mathbb E[Z_F^{\mathsf H}Z_F]$ |
|---|---|---|---|
| A | 1 | $M_D\odot M_C\odot B$ | $G_D\ast G_C\ast G_B$ |
| C | 3 | $M_D\odot B\odot M_A$ | $G_D\ast G_B\ast G_A$ |
| D | 4 | $M_C\odot B\odot M_A$ | $G_C\ast G_B\ast G_A$ |

每行依次计算

$$
\Sigma_F=(\bar\gamma H_F+\Lambda)^{-1},\qquad
M_F=\bar\gamma Y_F\bar Z_F^*\Sigma_F^{\mathsf T},\qquad
G_F=M_F^{\mathsf H}M_F+n_F\Sigma_F^{\mathsf T}.
$$

用反斜杠解线性系统。行向量按普通转置堆叠，故均值右端及二阶矩中的协方差均用普通转置，Gram 矩阵用共轭转置。C 使用本轮 A，D 使用本轮 A 和 C。

## 4. 共享精度

每个复高斯列先验贡献 $n_F\log\lambda_r-\lambda_r[G_F]_{rr}$。加上超先验得到

$$
\log q^*(\lambda_r)=(a_0+N_U+G+K-1)\log\lambda_r
-\lambda_r(b_0+[G_A+G_C+G_D]_{rr})+\mathrm{const}.
$$

因此后验是 Gamma，均值为

$$
\bar\lambda_r=\frac{a_0+N_U+G+K}{b_0+[G_A+G_C+G_D]_{rr}}.
$$

当前维度的形状参数为 $46+a_0$。固定 B 不贡献维度或列能量，否则其恒定列能量会阻碍收缩。

## 5. 噪声精度

更新 D 后重算 $\bar Z_A$。展开期望残差，交叉项用后验均值，重构能量用包含 B 的四个二阶矩。令 $\mathbf1$ 长度为 R，

$$
\begin{aligned}
E&=\mathbb E\|\mathcal Y-\mathcal X\|_F^2\\
&=\|Y_A\|_F^2-2\mathrm{Re}\,\mathrm{tr}(\bar Z_A^{\mathsf T}Y_A^{\mathsf H}M_A)
+\mathbf1^{\mathsf T}(G_A\ast G_B\ast G_C\ast G_D)\mathbf1.
\end{aligned}
$$

由 $(N+c_0-1)\log\gamma-(E+d_0)\gamma$ 得到
$q(\gamma)=\mathrm{Ga}(N+c_0,E+d_0)$，代码取 $\bar\gamma=N/E$。物理噪声精度为 $\bar\gamma/h^2$，信道重构仅乘一次 h。

## 6. 初始化、剪枝和输出

1. 按 A、C、D 顺序生成独立标准复高斯均值，行协方差初始化为单位阵。共享精度初值为形状参数除以初始共享速率，噪声精度初值为 N 除以初始噪声速率。
2. 每轮依次更新 A、C、D、共享精度、噪声精度，再剪枝。默认迭代 2000 轮。
3. 第 5 轮起，若 $\bar\lambda_r/\min_j\bar\lambda_j>1000$ 连续 3 轮则删除该列。同步缩减 B、三个均值、四个 Gram 矩阵、精度及原始编号。协方差在下一轮重新计算。
4. history.column_ids 保留原始 RIS 编号，history.shared_precision 使用原始列序，被删除列从删除当轮起记 NaN。无需再做排列匹配。输出 B 是保留的已知列。
5. 相对门限至少保留一列，无法判定全遮挡。精度不等于存在概率，门限沿用基线，尚待标定。剪枝后不保证变分下界单调。固定 B 也无法保证近共线路径可靠分离。

运行 main(1) 得到单样本结果。原始四因子算法保留在 src/vbcp.m。两种算法的初始化抽样数量不同，做配对实验时应复用同一观测并单独控制初始化。
