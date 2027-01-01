# 已知基站阵列因子的四阶贝叶斯张量分解与末轮路径判决

## 1. 输入、输出与假设

算法接收正交导频处理后的 RIS 观测。当前仿真没有 LoS，实际含有直达径时应先分离。假定同步、阵列已校准、已知 BS 与 RIS 的位置和朝向，每个 RIS 至多贡献一条候选路径。五个 RIS 对应五列，存在状态未知，迭代不删列。场景生成使用的 UE 位置、路径状态、目标 SNR 不传入推断。

## 2. 从物理观测到固定字典

令 $g=1,\ldots,G$，$k=1,\ldots,K$。导频满足 $XX^H=E_p I$，在导频符号内信道不变时

$$
Y^{\rm raw}_{g,k}=(H_{g,k}X+W_{g,k})X^H/E_p
=H_{g,k}+W_{g,k}X^H/E_p .
$$

原始独立圆对称复高斯噪声经处理后方差从 $\sigma_W^2$ 变为 $\sigma_W^2/E_p$。将矩阵按 UE、BS、配置、频率堆叠，尺寸为 $N_U\times N_B\times G\times K=8\times8\times8\times30$。定义 $v_n(\phi)=[1,e^{j\phi},\ldots,e^{j(n-1)\phi}]^T$，$q=2\pi d_{\rm ant}/\lambda_{\rm wave}$，$u_{P,l}=(p_l-p_P)/\|p_l-p_P\|$。按仓库中两端沿 y 轴的 ULA 和 xOz 平面 RIS 的符号约定，

$$
\begin{aligned}
a_{U,l}&=v_{N_U}(q[u_{U,l}]_y),&
b_l&=v_{N_B}(q[u_{B,l}]_y),\\
\psi_l&=-q(u_{B,l}+u_{U,l}),&
c_l^{\rm phys}&=\Omega_l^T[v_{N_z}([\psi_l]_z)\otimes v_{N_x}([\psi_l]_x)],\\
\tau_l&=(\|p_B-p_l\|+\|p_U-p_l\|)/c_0,&
d_l^{\rm phys}&=v_K(-2\pi\Delta f\tau_l).
\end{aligned}
$$

反射权重为普通转置，RIS 单元按 x 索引优先排列。物理信道为

$$
\mathcal H=\sum_{l=1}^{L}s_l\rho_l\,a_{U,l}\circ b_l\circ c_l^{\rm phys}\circ d_l^{\rm phys}.
$$

$B=[b_1,\ldots,b_L]$ 仅依赖已知几何。记 $N=N_UN_BGK$，$s=\|\mathcal Y^{\rm raw}\|_F/\sqrt N>0$。以观测 RMS 为固定尺度，令 $\mathcal Y=\mathcal Y^{\rm raw}/s$。把存在状态、复增益及尺度吸收到三个未知因子，得到工作模型

$$
\mathcal Y=\mathcal X+\mathcal N,\qquad
\mathcal X=\sum_l a_l\circ b_l\circ c_l\circ d_l.
$$

$A,C,D$ 分别有 $N_U,G,K$ 行，均有 $L$ 列。因子分解阶段不施加阵列流形约束。$s_l$ 描述生成模型，推断中没有显式二值后验。列的复尺度可以重新分配，外积重构保持不变。

## 3. LS 解混与逐路径 HOSVD 初值

$\odot$ 表示逐列 Kronecker 积，$\ast$ 表示逐元素乘法。展开保留其他维度的原顺序，最左下标变化最快。沿 BS 模式展开

$$
Y_{(2)}=BT+N_{(2)},\quad T=(D\odot C\odot A)^T.
$$

对 $\|Y_{(2)}-BT\|_F^2$ 求极小，正规方程为 $B^H B\widehat T=B^HY_{(2)}$。当前字典满列秩，$\widehat T=B^\dagger Y_{(2)}$，程序直接用反斜杠求解。解混噪声每列协方差为 $\gamma^{-1}(B^HB)^{-1}$，高相关几何下可能放大噪声。解混仅用于初始化，后续联合更新使用完整观测。

将第 $l$ 行按列优先恢复为 $U_l\in\mathbb C^{N_U\times G\times K}$。取三个模式展开矩阵的第一左奇异向量 $u,v,w$，令 $z=w\otimes v\otimes u$。因为 $\|z\|=1$，

$$
\arg\min_\alpha\|\operatorname{vec}(U_l)-\alpha z\|^2
=z^H\operatorname{vec}(U_l)=\alpha_l .
$$

令 $r=|\alpha_l|^{1/3}$，[初始化步骤](../src/vbcp.m) 返回

$$
m_{A,l}^{(0)}=re^{j\angle\alpha_l}u,\qquad
m_{C,l}^{(0)}=rv,\qquad m_{D,l}^{(0)}=rw.
$$

这里 $m_{F,l}$ 表示第 $l$ 列。未知因子的初始行协方差均为 $I_L$。初始共享精度为 $(a_0+N_U+G+K)/b_{\rm init}$，初始噪声精度为 $N/d_{\rm init}$。两个初始速率取自 initial_shared_rate 和 initial_noise_rate，均为 $10^{-6}$。

## 4. 概率模型与变分分解

采用复高斯密度及形状–速率参数化的 Gamma 分布。记 $\Lambda=\operatorname{diag}(\lambda_1,\ldots,\lambda_L)$。条件于已知 B，

$$
\begin{aligned}
p(\mathcal Y\mid A,C,D,\gamma)&=(\gamma/\pi)^N
\exp[-\gamma\|\mathcal Y-\mathcal X\|_F^2],\\
p(F\mid\lambda)&=\prod_{l=1}^{L}\mathcal{CN}(F_{:,l};0,\lambda_l^{-1}I_{n_F}),\quad F\in\{A,C,D\},\\
p(\lambda)&=\prod_l\operatorname{Ga}(\lambda_l;a_0,b_0),\qquad p(\gamma)\propto1/\gamma .
\end{aligned}
$$

$n_A=N_U,n_C=G,n_D=K$，$a_0=b_0=10^{-6}$。噪声精度采用与代码等价的零形状、零速率极限先验。初始化速率不在每轮重复加入。已知 B 无先验、无后验更新。

取 $q=q(A)q(C)q(D)q(\lambda)q(\gamma)$。最大化变分下界时每个变量块满足

$$
\log q^*(u)=\mathbb E_{-u}[\log p(\mathcal Y,A,C,D,\lambda,\gamma\mid B)]+\mathrm{const}.
$$

以下用 $\bar\gamma,\bar\Lambda$ 表示精度后验均值。

## 5. 复高斯因子更新

对 $(F,n)=(A,1),(C,3),(D,4)$ 有 $Y_{(n)}=FZ_F^T+N_{(n)}$。把第 $i$ 行普通转置为列 $f_i,y_i$，则 $y_i=Z_F f_i+n_i$。定义 $\widehat Z_F=\mathbb E Z_F$，$H_F=\mathbb E[Z_F^HZ_F]$。展开平方残差并保留包含 $f_i$ 的项，

$$
\log q^*(f_i)=-f_i^H(\bar\gamma H_F+\bar\Lambda)f_i+
2\bar\gamma\operatorname{Re}(f_i^H\widehat Z_F^H y_i)+\mathrm{const}.
$$

配方得 $q(f_i)=\mathcal{CN}(\mu_i,\Sigma_F)$，其中
$\Sigma_F=(\bar\gamma H_F+\bar\Lambda)^{-1}$，
$\mu_i=\bar\gamma\Sigma_F\widehat Z_F^Hy_i$。将各行堆叠，

$$
M_F=\bar\gamma Y_{(n)}\overline{\widehat Z_F}\Sigma_F^T,\qquad
G_F=\mathbb E[F^HF]=M_F^HM_F+n_F\Sigma_F^T .
$$

上横线在设计矩阵上表示逐元素共轭。由于 $F^HF=\sum_i\bar f_i f_i^T$，协方差项使用普通转置。$G_B=B^HB$。逐列 Kronecker 积的内积等于对应列内积的乘积，结合因子独立近似得到以下更新。

### 5.1 UE 模式

$$
\begin{aligned}
\widehat Z_A&=M_D\odot M_C\odot B,& H_A&=G_D\ast G_C\ast G_B,\\
\Sigma_A&=(\bar\gamma H_A+\bar\Lambda)^{-1},&
M_A&=\bar\gamma Y_{(1)}\overline{\widehat Z_A}\Sigma_A^T,\\
G_A&=M_A^HM_A+N_U\Sigma_A^T.
\end{aligned}
$$

### 5.2 RIS 配置模式

使用本轮刚更新的 $M_A,G_A$。

$$
\begin{aligned}
\widehat Z_C&=M_D\odot B\odot M_A,& H_C&=G_D\ast G_B\ast G_A,\\
\Sigma_C&=(\bar\gamma H_C+\bar\Lambda)^{-1},&
M_C&=\bar\gamma Y_{(3)}\overline{\widehat Z_C}\Sigma_C^T,\\
G_C&=M_C^HM_C+G\Sigma_C^T .
\end{aligned}
$$

### 5.3 子载波模式

使用本轮刚更新的 A、C。

$$
\begin{aligned}
\widehat Z_D&=M_C\odot B\odot M_A,& H_D&=G_C\ast G_B\ast G_A,\\
\Sigma_D&=(\bar\gamma H_D+\bar\Lambda)^{-1},&
M_D&=\bar\gamma Y_{(4)}\overline{\widehat Z_D}\Sigma_D^T,\\
G_D&=M_D^HM_D+K\Sigma_D^T.
\end{aligned}
$$

## 6. 共享精度与噪声精度

每个复高斯列贡献 $n_F\log\lambda_l-\lambda_l\|F_{:,l}\|^2$。加上 Gamma 先验得到

$$
\begin{aligned}
\log q^*(\lambda_l)&=(a-1)\log\lambda_l-b_l^{\rm rate}\lambda_l+\mathrm{const},\\
a&=a_0+N_U+G+K,\\
b_l^{\rm rate}&=b_0+\operatorname{Re}[G_A+G_C+G_D]_{ll},\\
q^*(\lambda_l)&=\operatorname{Ga}(a,b_l^{\rm rate}),\qquad
\bar\lambda_l=a/b_l^{\rm rate}.
\end{aligned}
$$

固定的 $G_B$ 不进入共享精度。三个后验均值都很小时，协方差仍可使速率保持非零。因此精度比不必超过某个固定值才有稀疏恢复效果。

令 $R=\mathbb E\|\mathcal Y-\mathcal X\|_F^2$。对噪声精度保留 $(N-1)\log\gamma-\gamma R$，得到 $q^*(\gamma)=\operatorname{Ga}(N,R)$ 和 $\bar\gamma=N/R$。为计算 $R$，先用本轮最新 C、D 重算 $\widehat Z_A$。有

$$
\begin{aligned}
\mathbb E[X_{(1)}]&=M_A\widehat Z_A^T,\\
\mathbb E\|\mathcal X\|_F^2
&=\sum_{l,r}\mathbb E[(a_l^Ha_r)(b_l^Hb_r)(c_l^Hc_r)(d_l^Hd_r)]\\
&=\mathbf1^T(G_A\ast G_B\ast G_C\ast G_D)\mathbf1,\\
R&=\|Y_{(1)}\|_F^2-2\operatorname{Re}\operatorname{tr}(\widehat Z_A^T Y_{(1)}^H M_A)
+\operatorname{Re}\{\mathbf1^T(G_A\ast G_B\ast G_C\ast G_D)\mathbf1\}.
\end{aligned}
$$

噪声更新保留 $G_B$ 和未知因子的协方差。代码用线性求解获得协方差，迭代内部使用归一化精度，返回物理噪声方差 $s^2 / γ$。

## 7. 末轮路径存在性判决

采用后验均值重构分量的平方范数。这里不加协方差，因而与共享精度中的二阶矩不同。

$$
E_l=\|m_{A,l}\|^2\|b_l\|^2\|m_{C,l}\|^2\|m_{D,l}\|^2,\qquad
\eta_l=\frac{E_l}{\max_r E_r},\qquad
\widehat{\mathcal L}=\{l:\eta_l>\epsilon\}.
$$

外积的尺度重分配不改变 $E_l$。恢复物理能量要乘 $s^2$，归一化时该因子抵消。[判决步骤](../src/vbcp.m) 对非零列用双输出 log2 将四个范数分为尾数与二进制指数。逐列相乘尾数、相加指数，统一减去最大的指数和后用 pow2 恢复缩放幅度，再除以最大幅度并平方。公共缩放在比值中抵消，避免极小范数直接连乘下溢及自然对数往返造成的门限误判。任一零因子使该分量能量为零。所有分量能量均为零时令所有 $\eta_l=0$ 并返回空集合。这里假设原始观测 RMS 非零。


输出 M_A、M_C、M_D 三个全列因子、active 掩码、H_est 物理尺度信道及 noise_var。默认相对功率门限为 $10^{-6}$。只要存在非零分量，最强列的相对功率就是 1。该判决不适用于全部路径遮挡的纯噪声场景。
