# 已知基站阵列因子的四阶贝叶斯张量分解与末轮路径判决

## 1. 输入、输出与假设

算法接收正交导频处理后的 RIS 观测。当前仿真没有 LoS，实际含有直达径时应先分离。假定同步、阵列已校准、已知 BS 与 RIS 的位置和朝向，每个 RIS 至多贡献一条候选路径。五个 RIS 对应五列，存在状态未知，迭代不删列。场景生成使用的 UE 位置、路径状态、目标 SNR 不传入推断。

在仓库根目录使用 MATLAB R2022a

~~~matlab
out = main(1);
r = load(fullfile(out, 'trial_001.mat'));
disp(r.active_ids)
addpath('experiments')
results = verify_proposed();
verify_path_boundaries();
~~~

[入口](../main.m) 保存全部归一化因子、观测、配置权重、离线真值、判决与判决后 NMSE。直接调用 [正式算法](../src/vbcp_proposed.m) 时，前四个输出依次为 $M_A,B,M_C,M_D$，第五个为 history。需要逐轮诊断时再请求第六个输出 snapshots 和第七个输出 info。后者包括 LS 解混结果、初值和分段计时。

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

令 $r=|\alpha_l|^{1/3}$，[初始化函数](../src/init_known_B_ls.m) 返回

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

噪声更新保留 $G_B$ 和未知因子的协方差。代码用线性求解获得协方差，迭代内部使用归一化精度，history.noise_precision 保存物理尺度 $\bar\gamma/s^2$。history.shared_precision 每行按原 RIS 编号保存本轮的 $\bar\lambda$。

## 7. 末轮路径存在性判决

采用后验均值重构分量的平方范数。这里不加协方差，因而与共享精度中的二阶矩不同。

$$
E_l=\|m_{A,l}\|^2\|b_l\|^2\|m_{C,l}\|^2\|m_{D,l}\|^2,\qquad
\eta_l=\frac{E_l}{\max_r E_r},\qquad
\widehat{\mathcal L}=\{l:\eta_l>\epsilon\}.
$$

外积的尺度重分配不改变 $E_l$。恢复物理能量要乘 $s^2$，归一化时该因子抵消。[判决函数](../src/detect_paths.m) 对非零列用双输出 log2 将四个范数分为尾数与二进制指数。逐列相乘尾数、相加指数，统一减去最大的指数和后用 pow2 恢复缩放幅度，再除以最大幅度并平方。公共缩放在比值中抵消，避免极小范数直接连乘下溢及自然对数往返造成的门限误判。任一零因子使该分量能量为零。所有分量能量均为零时令所有 $\eta_l=0$ 并返回空集合。这里假设原始观测 RMS 非零。

history.active 为长度 L 的逻辑行向量，history.active_ids 为有效物理编号，history.estimated_rank 为其个数。history.column_ids 始终为 1 到 L，不能用它统计检出数。history.relative_energy 保存判决前全部相对能量。后续按 active_ids 索引完整因子与对应反射配置。离线评价时注意真值数组是否含 LoS 首位或仅保留有效列，详见 [MUSIC 参数提取与索引约定](music-parameter-estimation.md)。

默认 $\epsilon=10^{-6}$ 表示相对最强分量功率低 60 dB 的暂定容差。此前固定几何的 [消融记录](ard-no-pruning-results.md) 每格只有五次试验。当前门限未验证极弱路径或全遮挡纯噪声条件。只要存在一个非零分量就必有最大比值 1，因而该规则单独使用不能可靠拒绝纯噪声。判决输出也不代表后验存在概率。

## 8. 完整算法与回归

1. 计算 RMS、三个展开矩阵和固定的 B、$G_B$。
2. 对 BS 模式做 LS 解混，对每条三阶候选张量做秩一 HOSVD，按第 3 节初始化均值、二阶矩及精度。
3. 循环至配置轮数，默认 100。每轮依次更新 A、C、D 和各自二阶矩，再更新共享精度和噪声精度。全程保持 L 列。
4. 仅在末轮调用一次能量判决，输出原始列顺序的全部因子及有效集合 $I$。
5. 入口计算 $\widehat H_{(1)}=s M_{A,I}(M_{D,I}\odot M_{C,I}\odot B_I)^T$。空集合返回零重构。仿真真值仅用于计算判决后线性 NMSE。

[回归脚本](../experiments/verify_proposed.m) 以关闭硬剪枝且显式传入 LS 初始化的历史实现为参照。按 11111、01111、11110、10001、01110 五种 RIS 状态分别取 −10、10、30 dB，使用首个历史种子。检查初值、全部快照、共享精度、噪声精度、有效编号和物理信道恢复。逐轮数值要求相同，判决前后信道差除以真信道范数要求小于 $10^{-10}$。另测零列、全零因子、非连续编号和极小能量。此脚本用于一致性检查，不替代独立统计实验。

历史函数 vbcp.m、vbcp_known_B.m 仍可使用。复现旧实验应加载当批配置或显式恢复当时的 max_iter 和 prune_enable。正式算法不读取 initial_rank 或任何剪枝参数。
