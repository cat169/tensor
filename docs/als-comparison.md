# 已知基站因子下的独立与联合最小二乘

## 1. 模型与共同初值

本轮假定无直达径，五条 RIS 路径均存在。按 UE、BS、配置、子载波排列观测，尺寸为 $8\times8\times8\times30$。令 $s=\|\mathcal Y_{\rm raw}\|_F/\sqrt{N_U N_B G K}$，以下使用 $\mathcal Y=\mathcal Y_{\rm raw}/s$。复增益吸收进未知列。

$$
\mathcal Y=\sum_{l=1}^5 a_l\circ b_l\circ c_l\circ d_l+\mathcal N,\quad
B_{jl}=\exp\left(j_{\rm im}(j-1)\frac{2\pi d}{\lambda}
\frac{y_l-y_B}{\|p_l-p_B\|_2}\right).
$$

$j_{\rm im}$ 为虚数单位，$d$ 为阵元间距。$B$ 由已知几何计算。用 $\odot$ 表示逐列 Kronecker 积，$\ast$ 表示逐元素乘法，上横线表示共轭。展开时保留剩余维度原顺序，最左下标变化最快。

$$
Y_{(2)}=BT+N_{(2)},\qquad T=(D\odot C\odot A)^T.
$$

假设 $B$ 满列秩。对每个观测列解最小二乘，得 $\widehat T=B^\dagger Y_{(2)}$。将第 $l$ 行按列优先重排为 $U_l\in\mathbb C^{N_U\times G\times K}$。取三个展开矩阵的首左奇异向量 $u,v,w$。令 $q=w\otimes v\otimes u$，因 $q^Hq=1$，最小化 $\|\mathrm{vec}(U_l)-\alpha q\|^2$ 得 $\alpha=q^H\mathrm{vec}(U_l)$。将 $|\alpha|^{1/3}$ 分给各向量，相位放入第一列因子 $u$。B、C、D 三组共享这份初值。

## 2. B 组逐路径 ALS

求 $\min_{a,c,d}\|U_l-a\circ c\circ d\|_F^2$，省略路径下标。固定 $c,d$，令 $z=d\otimes c$。对 $\|U_{(1)}-az^T\|_F^2$ 关于 $\bar a$ 求导并令其为零，得 $a(z^T\bar z)=U_{(1)}\bar z$。利用 Kronecker 积范数相乘，循环置换得到

$$
\begin{aligned}
a&=U_{(1)}\overline{(d\otimes c)}/(\|d\|^2\|c\|^2),\\
c&=U_{(2)}\overline{(d\otimes a)}/(\|d\|^2\|a\|^2),\\
d&=U_{(3)}\overline{(c\otimes a)}/(\|c\|^2\|a\|^2).
\end{aligned}
$$

每一步使用最新因子，各路径独立。该目标对解混后的各行残差分别求平方和。

## 3. C 组联合 ALS

固定 $B$，直接最小化 $\|Y_{(2)}-BT\|_F^2$。令

$$
Z_A=D\odot C\odot B,\quad Z_C=D\odot B\odot A,\quad Z_D=C\odot B\odot A.
$$

依次取 $(F,n)=(A,1),(C,3),(D,4)$。对 $\|Y_{(n)}-F Z_F^T\|_F^2$ 求导得到

$$
F(Z_F^T\overline{Z_F})=Y_{(n)}\overline{Z_F}.
$$

设 $G_F=F^HF$。逐列内积可分解为各模式内积之积，故

$$
\begin{aligned}
A&=Y_{(1)}\bar Z_A[(G_D\ast G_C\ast G_B)^T]^{-1},\\
C&=Y_{(3)}\bar Z_C[(G_D\ast G_B\ast G_A)^T]^{-1},\\
D&=Y_{(4)}\bar Z_D[(G_C\ast G_B\ast G_A)^T]^{-1}.
\end{aligned}
$$

上式要求相应设计矩阵满列秩。程序直接对 $Z_F F^T\simeq Y_{(n)}^T$ 使用反斜杠求解，外侧采用普通转置。两种 ALS 每轮后均衡三个未知列的范数，保持外积不变。

## 4. 等价条件与噪声

记 $E=\widehat T-T$。由于 $B^H(Y_{(2)}-B\widehat T)=0$，展开平方后交叉项消失，

$$
\|Y_{(2)}-BT\|_F^2=\|(I-BB^\dagger)Y_{(2)}\|_F^2+
\mathrm{tr}(E^HB^HBE).
$$

第一项与未知因子无关。独立目标为 $\mathrm{tr}(E^HE)$。若 $B^HB=N_B I$，两者最优解集合相同。同初值、同更新顺序、各子问题解唯一时，每轮重构应一致。

物理尺度白噪声经解混后每列协方差为 $\sigma^2(B^HB)^{-1}$。两列等范数且归一化内积模为 $r$ 时，相对正交情况的方差倍率为 $1/(1-r^2)$。五列应使用完整 Gram 逆的对角元。联合目标保留路径间相关性，实际收益还取决于其余因子和收敛情况。

## 5. 实验与复现

在仓库根目录运行 MATLAB R2022a

~~~matlab
addpath('experiments')
verify_als
out = run_als_comparison()
~~~

固定现有几何，SNR 取 −10、0、10、20、30 dB，每档 10 个样本。跨 SNR 重用相同试验种子。A 为原始随机 VBCP，B 为独立 ALS，C 为联合 ALS，D 为固定基站因子的 VBCP。均保留五列并运行 100 轮，关闭硬剪枝，保留 VB 精度更新。固定轮数用于比较轨迹，不代表已收敛。B 与 C 隔离联合拟合的影响，C 与 D 比较整个变分推断过程。A 与 D 同时改变初始化和已知因子的使用。此轮不评估检测和定位。

离线按已知 BS 响应最大化总归一化相关性对 A 做一对一匹配。固定列不重排。用三个未知因子的平均方向相似度比较 1、5 原配与交叉配对，交叉得分较高仅标记疑似互换。逐径和整体 NMSE 先恢复物理尺度，先平均线性值再转 dB。方向误差为 $1-|x^Hy|^2/(\|x\|^2\|y\|^2)$。计时含初始化与快照，不含离线评价。