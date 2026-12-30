# 四阶张量定位第一阶段｜MATLAB 实现规范

在独立 tensor 仓库中实现下行信号生成、贝叶斯 CP 分解、秩估计与离线评价。本文自包含，沿用推导笔记编号。只做一个场景，暂不实现物理路径关联、MUSIC 和 NLS。评价时的匈牙利匹配仅供离线评分。

## 1　配置与场景

所有系统和实验常数集中到 config.m，物理量用米、秒、赫兹、弧度。算法独立接收维度、迭代参数及初始化，不接收完整真值配置。

| 参数 | 值 |
|---|---|
| NB、NU、Nx、Nz、NR | 5、5、5、5、25 |
| L、Rmax、真实有效数 | 5、6、5 |
| 波长、阵元间距 | 0.0107 m、半波长 |
| 带宽、K、子载波间隔 | 40 MHz、30、40e6/30 Hz |
| 配置 G、导频长度 T | 8、5 |
| 路径指数、1 m 参考功率增益 | 2.5、−15 dB |
| 最大轮数、c0、d0 | 50、1e-6、1e-6 |
| 剪枝 | 第 5 轮起检查，相对门限 1000，连续 3 轮 |
| 首轮实验默认值 | 30 dB，先单次再 100 次，基础种子 20261230 |

| 设备 | x | y | z |
|---|---:|---:|---:|
| BS | 50 | −2 | 10 |
| UE | −50 | −6 | 1.5 |
| RIS 1 | −23 | 5 | 5 |
| RIS 2 | 23 | 13 | 6 |
| RIS 3 | 33 | 19 | 4 |
| RIS 4 | 49 | 19 | 7 |
| RIS 5 | −40 | 10 | 5 |

收发 ULA 阵元沿正 y 轴排列。RIS 平行于 xOz，正面朝负 y。各阵列从参考阵元起编号，坐标作为远场参考点。BS、UE 同步，阵列响应跨子载波不变。路径状态按直达、RIS 1 至 5 排列为 [0,1,1,1,1,1]。保留真实路径功率差，不做逐路径等功率归一化。

## 2　生成观测

记 $p_B,p_U,p_l$ 为三维列坐标，$u(p,q)=(q-p)/\|q-p\|_2$ 指从 p 看向 q 的单位向量。采用传播相位负指数，阵列响应正指数、收发外积普通转置。$\mathbf e_x,\mathbf e_y,\mathbf e_z$ 为坐标轴单位向量。令 $a_N(v)=[e^{jnv}]_{n=0}^{N-1}$ 为列向量。

对反射路径 $l=1,\ldots,5$，设 $d_{B,l}=\|p_l-p_B\|$、$d_{U,l}=\|p_l-p_U\|$，取 $c=3\times10^8$ m/s，

$$
\begin{aligned}
\tau_l&=(d_{B,l}+d_{U,l})/c,\\
\varphi_{l,b}&=\pi\mathbf e_y^{\mathsf T}u(p_B,p_l),\qquad
\varphi_{l,u}=\pi\mathbf e_y^{\mathsf T}u(p_U,p_l),\\
\varphi_{l,q}&=\pi\mathbf e_q^{\mathsf T}[u(p_l,p_B)+u(p_l,p_U)],\qquad q=x,z.
\end{aligned}
$$

令 $\beta_0=10^{-15/10}$，按功率参考值转换。每条链路每次试验独立抽取 $\psi\sim U[0,2\pi)$，试验内跨配置、导频和频率固定。距离以 1 m 为基准，幅度函数为 $a(d)=\sqrt{\beta_0}(d/1\,\mathrm m)^{-2.5/2}$（距离数值按米代入）。取

$$
\rho_l=a(d_{B,l})a(d_{U,l})e^{j(\psi_{B,l}+\psi_{U,l})}.
$$

每面 RIS 生成独立的 $25\times8$ 单位模随机相位矩阵 $\Omega_l$，各相位独立均匀分布于 $[0,2\pi)$。阵元 x 索引先变，跨子载波保持相同配置。

$$
b_l=\Omega_l^{\mathsf T}[a_{N_z}(\varphi_{l,z})\otimes a_{N_x}(\varphi_{l,x})].
$$

不额外乘 RIS 单元数。直达候选 $l=0$ 取 $b_0=\mathbf1_G$，$\tau_0=\|p_U-p_B\|/c$，收发相位分别用 $u(p_U,p_B)$、$u(p_B,p_U)$ 的 y 投影乘 $\pi$。本场景直达贡献为零，不给算法提供该状态。无显式莱斯散射、单元方向图损耗及异常值张量。

令 $a_{U,l}=a_{N_U}(\varphi_{l,u})$、$a_{B,l}=a_{N_B}(\varphi_{l,b})$。子载波 $k=0,\ldots,K-1$，配置 $g=1,\ldots,G$，按式（13）至（22）构造

$$
H_{g,k}=\sum_{l=0}^L s_l\rho_l b_{l,g}e^{-j2\pi k\Delta f\tau_l}a_{U,l}a_{B,l}^{\mathsf T}.
$$

默认用未归一化 DFT 导频 $X_{nt}=e^{-j2\pi(n-1)(t-1)/T}$，$XX^{\mathsf H}=E_p I$，$E_p=T$。令无噪声张量 $\mathcal X(:,:,g,k+1)=H_{g,k}$。预处理后目标 SNR 按张量总能量比定义，$M=N_UN_BGK$，

$$
\sigma_{\rm post}^2=\frac{\|\mathcal X\|_F^2}{M\,10^{\mathrm{SNR}_{\rm dB}/10}},\qquad
Y_{g,k}^{\rm raw}=H_{g,k}X+W_{g,k},\qquad
\mathcal Y(:,:,g,k+1)=Y_{g,k}^{\rm raw}X^{\mathsf H}/E_p .
$$

原始噪声元素独立服从 $\mathcal{CN}(0,E_p\sigma_{\rm post}^2)$。复标准正态由两组独立实标准正态组成并除以 $\sqrt2$。只加一次噪声。目标值按期望噪声能量设定，另存实测 $10\log_{10}(\|\mathcal X\|_F^2/\|\mathcal Y-\mathcal X\|_F^2)$，不按样本再缩放。真值因子按有效路径排列为 $\rho_la_{U,l},a_{B,l},b_l,[e^{-j2\pi k\Delta f\tau_l}]_k$。

## 3　初始化与实验配对

| 实验 | 初始列数 P | 剪枝 | 目的 |
|---|---:|---|---|
| A | 5 | 关 | 已知秩基准 |
| B | 6 | 关 | 观察冗余列收缩 |
| C | 6 | 开 | 未知秩估计 |

按试验号 m 从 1 开始用基础种子加 m−1 固定随机流。每次只生成一份信道、反射矩阵、噪声、观测和四个六列标准复高斯初始均值。B、C 完全共用初始值，A 取各矩阵前五列。各组使用独立状态副本。算法只读观测、初始矩阵及算法设置。仅 A 知真实列数。真实坐标、路径状态、因子、增益及噪声方差仅用于生成和评分。

$M_A,M_B,M_C,M_D$ 对应用户、基站、配置、时延，行数 $n_F=N_U,N_B,G,K$，列数为当前 P。行向量普通转置成列后定义后验协方差。各 $\Sigma_F=I_P$。初始后验速率 $\widetilde d_r^{(0)}=\widetilde f^{(0)}=10^{-6}$，与先验参数分开配置。令 $S=N_U+N_B+G+K=48$，$M=6000$，

$$
\bar\lambda_r^{(0)}=(c_0+S)/\widetilde d_r^{(0)},\quad
\bar\gamma^{(0)}=M/\widetilde f^{(0)},\quad
G_F=M_F^{\mathsf H}M_F+n_F\Sigma_F^{\mathsf T}.
$$

初始化全部二阶矩、原始列编号及零计数器。$\overline\Lambda=\operatorname{diag}(\bar\lambda)$。变量命名 MA、SigmaA、GA 等，精度为 lambda_mean、gamma_mean。P 随剪枝改变，Rmax 始终为 6。

## 4　四个独立更新函数

按 A、B、C、D 顺序立即刷新各自的均值、协方差和二阶矩。下表的排列用于 MATLAB 的 permute，再 reshape 为当前行数乘其余维度之积。$\odot$ 为按列 Kronecker 积，$\circledast$ 为逐元素乘积。

| 文件 | 排列 | 展开大小 | 均值设计矩阵 Z | 期望 Gram 矩阵 H | 公式 |
|---|---|---|---|---|---|
| update_factor_A.m | 1 2 3 4 | 5 × 1200 | $M_D\odot M_C\odot M_B$ | $G_D\circledast G_C\circledast G_B$ | 120–123 |
| update_factor_B.m | 2 1 3 4 | 5 × 1200 | $M_D\odot M_C\odot M_A$ | $G_D\circledast G_C\circledast G_A$ | 151–154 |
| update_factor_C.m | 3 1 2 4 | 8 × 750 | $M_D\odot M_B\odot M_A$ | $G_D\circledast G_B\circledast G_A$ | 182–185 |
| update_factor_D.m | 4 1 2 3 | 30 × 200 | $M_C\odot M_B\odot M_A$ | $G_C\circledast G_B\circledast G_A$ | 213–216 |

以下公式仅合并数学记号，每个函数各自实现对应三步。令 $Y_{(n)}$ 为当前展开，$Z_F,H_F$ 按表取值，

$$
\Sigma_F=(\bar\gamma H_F+\overline\Lambda)^{-1},\quad
M_F=\bar\gamma Y_{(n)}Z_F^*\Sigma_F^{\mathsf T},\quad
G_F=M_F^{\mathsf H}M_F+n_F\Sigma_F^{\mathsf T}.
$$

计算协方差用精度矩阵左除单位阵。星号为 conj，普通转置用点加单引号，共轭转置用单引号。原始展开满足 $Y_{(n)}\approx M_F Z_F^{\mathsf T}$。

## 5　精度与剪枝

四块全部刷新后，按式（249）至（253）更新共享精度，

$$
\widetilde d=d_0\mathbf1_P+\operatorname{Re}\operatorname{diag}(G_A+G_B+G_C+G_D),\qquad
\bar\lambda_r=(c_0+S)/\widetilde d_r.
$$

噪声精度用 Jeffreys 先验。按式（285）至（288）重建最新 $Z_A$，不能复用更新 A 之前的旧值。令 $H=G_A\circledast G_B\circledast G_C\circledast G_D$，

$$
\begin{aligned}
\widetilde f&=\|\mathcal Y\|_F^2-2\operatorname{Re}\operatorname{tr}[Z_A^{\mathsf T}(Y_{(1)}^{\mathsf H}M_A)]+\operatorname{Re}\sum_{r,s}H_{rs},\\
\bar\gamma&=M/\widetilde f.
\end{aligned}
$$

最后一项含全部元素。不可用均值张量残差替代期望。记录非正速率等异常并定位原因，不改写数值。

仅 C 在每轮更新噪声精度后按式（290）至（291）剪枝。第 5 轮开始，$\bar\lambda_r/\min_j\bar\lambda_j>10^3$ 时该列计数加一，否则清零。连续 3 轮删除，最早第 7 轮，不恢复。同步保留四个均值的对应列、协方差及二阶矩的对应行列、精度与速率向量、计数器和原始列编号。更新 P 和精度对角矩阵。所有组均运行 50 轮。

## 6　离线评价

- 重构 $\widehat{\mathcal X}$ 使用当前后验均值。每次记录线性误差比 $v=\|\mathcal X-\widehat{\mathcal X}\|_F^2/\|\mathcal X\|_F^2$ 和 $10\log_{10}v$。总体 NMSE 先平均线性比再转 dB。
- 保留列数为 Rhat。统计与真实 5 相比的低估、正确、高估频率。A 是已知秩，B 固定六列，两组列数仅为诊断，未知秩准确率评价 C。
- 对真实列 $f_l$ 和估计列 $m_r$，计算 $\xi_{lr}^{(F)}=|f_l^{\mathsf H}m_r|/(\|f_l\|\|m_r\|)$。零列定义为无恢复，得分 0。以四维相关性乘积为权重，用匈牙利算法最大化一一匹配总分。矩形权重矩阵补零至方阵。只求一次排列，四维共用。
- 每维误差为 $1-(\xi_{l,\pi(l)}^{(F)})^2$，未匹配真实路径误差为 1，按全部五条真实路径平均，另记多余分量数。不用满秩方阵的列空间夹角评价。真值匹配不得回传估计器。

## 7　验证与输出

1. 独立核对无噪声导频恢复、信道生成与真值 CP 合成、四种展开与直接外积的一致性。用小规模复数非零协方差例子复核二阶矩和噪声更新。记录实际误差，验证代码不混入主算法。
2. 先做单次 30 dB 配对实验，核对 B、C 在首次剪枝前轨迹相同。再做 100 次配对实验。无噪声只作代数核对，避免零残差影响 Jeffreys 更新。
3. 保存种子、配置、每轮 NMSE、秩、各列原始编号、共享精度、列能量、噪声精度、四维误差及删除记录。每次运行独立目录，保留一个 MAT、一份 CSV 汇总、必要曲线和简短分析。报告失败样本，不删样或替换种子。
