# 基于四阶分解因子的逐路径 MUSIC 参数提取

本文接续[固定 B 的贝叶斯分解](proposed-vbcp.md)，采用独立的一维 UE 搜索、一维时延搜索及二维 RIS 搜索。推导对应 [b012e19 的信号模型](../src/generate_signal.m) 和 [配置](../config.m)。第 8 节说明正式入口、诊断和验证方法。

## 1. 观测、物理编号与尺度模糊

输入为无 LoS 或已分离 LoS 的 RIS 观测分解结果。令 $\widehat{\mathcal L}$ 为 history.active_ids，$l$ 始终表示 RIS 物理编号。对每个 $l\in\widehat{\mathcal L}$ 读取下表中的数据。

| 数据 | 数学记号 | 当前尺寸 | 用途 |
|---|---|---|---|
| M_A(:,l) | $\widehat{\mathbf a}_l$ | 8×1 | UE 阵列相位 |
| M_D(:,l) | $\widehat{\mathbf d}_l$ | 30×1 | 级联时延 |
| M_C(:,l) | $\widehat{\mathbf c}_l$ | 8×1 | RIS 配置响应 |
| Omega(:,:,l) | $\boldsymbol\Omega_l$ | 25×8 | 生成该 RIS 的候选响应 |

固定的 $\mathbf B$ 已给出 BS 阵列响应与物理编号的对应关系。即使只检出 1、5，也直接取第 1、5 列及相应配置。所有因子保留完整五列，不能用列数代替有效秩。空集合时跳过搜索。

令 $\mathbf p_B,\mathbf p_U,\mathbf p_l$ 分别为 BS、UE 和 RIS 位置，$r_{P,l}=\|\mathbf p_P-\mathbf p_l\|_2$，$P\in\{B,U\}$。光速为 $c_0$，阵元相位尺度 $q=2\pi d_{\rm ant}/\lambda_{\rm wave}=\pi$。统一定义

$$
\mathbf v_N(\phi)=[1,e^{j\phi},\ldots,e^{j(N-1)\phi}]^{\mathsf T}. \tag{1}
$$

一个秩一项中，若将三个未知因子分别乘以非零复数且三者乘积为 1，四阶外积不变。复增益和 RMS 尺度也可吸收到列中。因此对正确检出的单径采用

$$
\begin{aligned}
\widehat{\mathbf a}_l&=\alpha_{A,l}\mathbf a_U(\varphi_{l,u})+\mathbf e_{A,l},\\
\widehat{\mathbf d}_l&=\alpha_{D,l}\mathbf d(\tau_l)+\mathbf e_{D,l},\\
\widehat{\mathbf c}_l&=\alpha_{C,l}\mathbf c_l(\varphi_{l,x},\varphi_{l,z})+\mathbf e_{C,l}.
\end{aligned}\tag{2}
$$

$\alpha$ 为每列的未知复尺度，$\mathbf e$ 包含分解误差。这里 $\mathbf c_l$ 专指 RIS 配置响应，$\mathbf b_l$ 留给已知 BS 因子。分开提取参数不意味着三个估计误差统计独立。目标为

$$
\boldsymbol\theta_l=[\tau_l,\varphi_{l,u},\varphi_{l,x},\varphi_{l,z}]^{\mathsf T}. \tag{3}
$$

## 2. 秩一 MUSIC 谱与消去复尺度的最小二乘

令 $\widehat{\mathbf y}=\alpha\mathbf h(\theta)+\mathbf e$ 表示式 (2) 中任一列。对非零估计列，取其张成的一维信号子空间，投影矩阵及正交补为

$$
\mathbf P_s=\frac{\widehat{\mathbf y}\widehat{\mathbf y}^{\mathsf H}}{\|\widehat{\mathbf y}\|_2^2},
\qquad \mathbf P_\perp=\mathbf I-\mathbf P_s. \tag{4}
$$

无误差且复尺度非零时，真实候选满足 $\mathbf P_\perp\mathbf h(\theta_0)=0$。将候选归一化后，投影残差为

$$
\begin{aligned}
J(\theta)&=\frac{\mathbf h^{\mathsf H}\mathbf P_\perp\mathbf h}{\mathbf h^{\mathsf H}\mathbf h}\\
&=1-\frac{|\mathbf h^{\mathsf H}\widehat{\mathbf y}|^2}
{\|\mathbf h\|_2^2\|\widehat{\mathbf y}\|_2^2}
=1-S(\theta).
\end{aligned}\tag{5}
$$

归一化 MUSIC 伪谱为 $1/J$。由 Cauchy–Schwarz 不等式，$0\le S\le1$。直接最大化 $S$ 即可避免理想谱峰处除零。该方法利用分解后每列的一维子空间，无需再对原始多径观测估计噪声子空间。

另从最小二乘出发，固定非零候选并展开平方项可得

$$
\begin{aligned}
\|\widehat{\mathbf y}-\alpha\mathbf h\|^2
&=\|\widehat{\mathbf y}\|^2-2\operatorname{Re}\{\alpha^*\mathbf h^{\mathsf H}\widehat{\mathbf y}\}+|\alpha|^2\|\mathbf h\|^2,\\
\widehat\alpha(\theta)&=\frac{\mathbf h^{\mathsf H}\widehat{\mathbf y}}{\|\mathbf h\|^2},\\
\min_\alpha\|\widehat{\mathbf y}-\alpha\mathbf h\|^2
&=\|\widehat{\mathbf y}\|^2[1-S(\theta)].
\end{aligned}\tag{6}
$$

因此两种准则具有相同最优解，任意非零复尺度不改变谱峰。该等价性无需高斯假设，也不保证有色分解误差下的统计最优性。零估计列无方向信息，零范数候选无法归一化，均不可用作谱峰。若没有有效候选，应记录失败。

## 3. UE 空间相位的一维估计

UE 的 ULA 沿 y 轴排列，从 UE 指向 RIS 的方向投影为

$$
\varphi_{l,u}=q\frac{y_l-y_U}{r_{U,l}},\qquad
\mathbf a_U(\varphi)=\mathbf v_{N_U}(\varphi). \tag{7}
$$

因为 $\|\mathbf a_U\|^2=N_U$，代入式 (5) 后可以消去与搜索无关的分母：

$$
\begin{aligned}
\widehat\varphi_{l,u}
&=\arg\max_{\varphi\in[-\pi,\pi)}
|\mathbf a_U^{\mathsf H}(\varphi)\widehat{\mathbf a}_l|^2\\
&=\arg\max_{\varphi\in[-\pi,\pi)}
\left|\sum_{n=0}^{N_U-1}[M_A]_{n+1,l}e^{-jn\varphi}\right|^2 .
\end{aligned}\tag{8}
$$

半波长 ULA 的两个端射方向在 $\pm\pi$ 处等价，采用半开区间固定相位代表元。搜索网格首尾相邻，精化区间跨边界时需要周期延拓。该相位仅提供一个方向投影。

## 4. 传播时延的一维估计

BS 与 UE 同步，级联时延及频率响应为

$$
\tau_l=\frac{r_{B,l}+r_{U,l}}{c_0},\qquad
[\mathbf d(\tau)]_{k+1}=e^{-j2\pi k\Delta f\tau},\quad k=0,\ldots,K-1. \tag{9}
$$

利用 $\|\mathbf d\|^2=K$，得到

$$
\begin{aligned}
\widehat\tau_l
&=\arg\max_{\tau\in\mathcal T_l}|\mathbf d^{\mathsf H}(\tau)\widehat{\mathbf d}_l|^2\\
&=\arg\max_{\tau\in\mathcal T_l}
\left|\sum_{k=0}^{K-1}[M_D]_{k+1,l}e^{+j2\pi k\Delta f\tau}\right|^2 .
\end{aligned}\tag{10}
$$

式 (8) 与式 (10) 的指数符号相反，均来自候选响应的共轭转置。首个子载波对应物理索引 0。

对整数 $m$，$\mathbf d(\tau+m/\Delta f)=\mathbf d(\tau)$。当前 $K=30$，带宽 $W=40$ MHz，$\Delta f=W/K$，得到

$$
T_{\rm amb}=1/\Delta f=750\ {\rm ns},\qquad c_0T_{\rm amb}=225\ {\rm m}. \tag{11}
$$

若场景已知满足级联距离小于 225 m，则利用已知第一跳长度取

$$
\mathcal T_l=[r_{B,l}/c_0,\ T_{\rm amb}). \tag{12}
$$

225 m 限制的是两跳总长。第一跳下界本身不能排除跨周期解。若场景超出上述范围，需另给允许的距离区间或解决整数周模糊。无模糊周期与由带宽决定的分辨尺度 $1/W=25$ ns 含义不同。局部精化可在 ns 单位下进行，代入指数和输出时统一转换成秒。

## 5. RIS 二维复合空间相位估计

### 5.1 相位符号及物理可行域

RIS 平行于 xOz 平面。定义从 RIS 指向 BS 的已知单位向量 $\mathbf w_l=(\mathbf p_B-\mathbf p_l)/r_{B,l}$ 和从 RIS 指向 UE 的未知单位向量 $\mathbf u_l=(\mathbf p_U-\mathbf p_l)/r_{U,l}$。这两个方向与信号生成器中的 bs_direction 和 ue_direction 分别反向，因此生成器对两者之和取负号。对 $i\in\{x,z\}$，

$$
\mu_{l,i}=q w_{l,i},\qquad
\varphi_{l,i}=\mu_{l,i}+q u_{l,i}
=q\left(\frac{p_{B,i}-p_{l,i}}{r_{B,l}}+\frac{p_{U,i}-p_{l,i}}{r_{U,l}}\right). \tag{13}
$$

注意 UE 投影的方向相反，式 (7) 等价于 $\varphi_{l,u}=-q u_{l,y}$。由 $\|\mathbf u_l\|^2=1$ 得到

$$
\mathcal D=\{(u_x,u_z):u_x^2+u_z^2\le1\},\qquad
(\varphi_x-\mu_{l,x})^2+(\varphi_z-\mu_{l,z})^2\le q^2. \tag{14}
$$

在统一的闭单位圆盘上搜索，映射后自然落入各 RIS 对应的相位圆盘。复合相位含已知偏移，可能超出 $[-\pi,\pi)$。保留式 (13) 的几何代表元。独立方案不把估计的 UE 相位代入式 (14) 强制降维。

### 5.2 反射配置压缩及索引顺序

令 $n_x=0,\ldots,N_x-1$，$n_z=0,\ldots,N_z-1$。RIS 单元索引 $m=1+n_x+N_x n_z$，x 最快。定义

$$
\begin{aligned}
[\mathbf a_R]_{m}&=e^{j(n_x\varphi_x+n_z\varphi_z)},\\
\mathbf a_R(\varphi_x,\varphi_z)&=\mathbf v_{N_z}(\varphi_z)\otimes\mathbf v_{N_x}(\varphi_x),\\
[\mathbf c_l]_g&=\sum_{n_z=0}^{N_z-1}\sum_{n_x=0}^{N_x-1}
[\boldsymbol\Omega_l]_{1+n_x+N_xn_z,g}\,e^{j(n_x\varphi_x+n_z\varphi_z)},\\
\mathbf c_l(\varphi_x,\varphi_z)&=\boldsymbol\Omega_l^{\mathsf T}\mathbf a_R(\varphi_x,\varphi_z).
\end{aligned}\tag{15}
$$

当前维度为 $(8\times25)(25\times1)=8\times1$。生成候选时对反射权重取普通转置；计算谱分数时对整个候选响应取共轭转置。直接使用 25 维阵列响应无法与 8 维因子列匹配。

### 5.3 归一化二维谱

令 $\mathbf h_l(u_x,u_z)=\mathbf c_l(\mu_{l,x}+qu_x,\mu_{l,z}+qu_z)$。由式 (4) 构造

$$
\mathbf P_{C,l}^\perp=\mathbf I_G-
\frac{\widehat{\mathbf c}_l\widehat{\mathbf c}_l^{\mathsf H}}{\|\widehat{\mathbf c}_l\|^2},
\quad P_l(u_x,u_z)=
\frac{\mathbf h_l^{\mathsf H}\mathbf h_l}
{\mathbf h_l^{\mathsf H}\mathbf P_{C,l}^\perp\mathbf h_l}. \tag{16}
$$

候选能量为 $\mathbf a_R^{\mathsf H}\overline{\boldsymbol\Omega_l}\boldsymbol\Omega_l^{\mathsf T}\mathbf a_R$。随机配置下一般随方向变化。忽略它会使高能量候选受到偏爱。代入式 (5)，仅消去估计列范数这一常数，

$$
(\widehat u_{l,x},\widehat u_{l,z})=
\arg\max_{(u_x,u_z)\in\mathcal D,\ \|\mathbf h_l\|>0}
\frac{|\mathbf h_l^{\mathsf H}(u_x,u_z)\widehat{\mathbf c}_l|^2}
{\|\mathbf h_l(u_x,u_z)\|^2}. \tag{17}
$$

再将方向余弦还原为两个复合空间相位。

$$
\widehat\varphi_{l,x}=\mu_{l,x}+q\widehat u_{l,x},\qquad
\widehat\varphi_{l,z}=\mu_{l,z}+q\widehat u_{l,z}. \tag{18}
$$

若需跨路径比较峰值，使用式 (5) 的完整分母。分数接近 1 表示方向吻合，不等价于路径存在概率。

### 5.4 可辨识性与错误谱峰

当两个候选非零响应只相差一个复标量时，它们在式 (5) 中不可区分。等价判据为

$$
\frac{|\mathbf h_l(\mathbf u)^{\mathsf H}\mathbf h_l(\mathbf u')|^2}
{\|\mathbf h_l(\mathbf u)\|^2\|\mathbf h_l(\mathbf u')\|^2}=1. \tag{19}
$$

这里 $\mathbf u,\mathbf u'$ 只含 x、z 分量。$G=8<N_R=25$ 意味着无法任意反演 25 维向量，但候选仅由两个实参数决定，仍可直接匹配。维度计数不能证明全局唯一。半波长时圆盘上的 $(1,0)$ 与 $(-1,0)$、$(0,1)$ 与 $(0,-1)$ 分别产生相同响应。随机压缩还可能使相隔较远的候选高度相似。

局部检查可令 $H=[\partial_{u_x}\mathbf h_l,\partial_{u_z}\mathbf h_l]$。由式 (15)，对 $u_i$ 求导相当于在单元求和中乘 $jq n_i$。消去未知复尺度后，内点一阶可辨识的充分条件为

$$
\operatorname{Re}\left\{H^{\mathsf H}
\left(\mathbf I-\frac{\mathbf h_l\mathbf h_l^{\mathsf H}}{\|\mathbf h_l\|^2}\right)H\right\}\succ0. \tag{20}
$$

因为对任意实扰动 $\delta$，对应二次型等于投影后扰动的平方范数。最小特征值很小时应检查局部谱峰是否平坦。此检查不排除远处别名峰，也不作为额外的检测门限。

## 6. 搜索流程和参数输出

以下给出待验证的数值搜索起点，网格间距不代表最终误差。精化只优化同一个归一化分数。

| 参数 | 粗网格建议 | 精化时的约束 |
|---|---|---|
| UE 相位 | 一个周期，间隔约 0.01 rad | 周期延拓后在峰附近一维精化 |
| 时延 | 式 (12)，间隔 1 ns | 保留合法端点，禁止越过物理范围 |
| RIS 方向余弦 | 两轴间隔 0.02，保留闭圆盘内点 | 补采圆周，分别精化不同局部峰并比较边界值 |

二维粗网格在方形区域共有 $101^2$ 个点。可预先生成公共方向项，再叠加每个 RIS 的已知空间相位和反射配置。下文给出三峰精化与停止容差。

**算法 1　逐路径独立参数提取**

1. 初始化长度 L 的四个参数向量为 NaN。读取有效物理编号，集合为空时直接返回。
2. 对每个有效编号 $l$，取三列因子和 $\boldsymbol\Omega_l$，检查列是否具有可用方向。
3. 根据式 (8) 求 UE 空间相位。根据式 (10) 和 (12) 求级联传播时延。
4. 仅用已知 BS、RIS 几何计算 $\mu_{l,x},\mu_{l,z}$。按式 (15) 构造候选，按式 (17) 做二维搜索，按式 (18) 恢复相位。
5. 将结果写回第 $l$ 项。保留有效编号和失败标记，缺失参数不得作为零值进入定位。

输出 active_ids、phi_u、tau、phi_x、phi_z。时延以秒保存，相位以弧度保存。以 S4 为例，只有第 1、5 项可写入。后续定位使用式 (3) 的参数顺序。几何一致性关系

$$
\left(\frac{\widehat\varphi_{l,x}-\mu_{l,x}}q\right)^2+
\left(\frac{\widehat\varphi_{l,z}-\mu_{l,z}}q\right)^2+
\left(\frac{\widehat\varphi_{l,u}}q\right)^2\approx1 \tag{21}
$$

可用于结果诊断。估计误差会造成偏离，本阶段不据此修改谱峰。

## 7. 验证基准与误差统计

### 7.1 真值索引

[生成器](../src/generate_signal.m) 同时保存候选参数与压缩后的有效因子。即便关闭 LoS，部分数组仍预留首位。

| 需要核对的量 | 第 l 个 RIS 的真值位置 |
|---|---|
| UE 相位、时延 | truth.phi_u(l+1)、truth.tau(l+1) |
| RIS 复合相位 | truth.phi_x(l)、truth.phi_z(l) |
| 真实因子 | 先找满足 truth.path_ids(j)=l 的 j，再取 truth.A、truth.C、truth.D 第 j 列 |
| 估计因子及配置 | M_A、M_C、M_D 的第 l 列和 Omega 的第 l 页 |

用当前配置坐标直接代入式 (7)、(9)、(13) 得到下表。仅供离线核验，未运行 MUSIC。

| RIS | 级联时延/ns | UE 相位/rad | x 复合相位/rad | z 复合相位/rad |
|---|---:|---:|---:|---:|
| 1 | 342.897319 | 1.176863 | 0.231341 | -0.160757 |
| 2 | 355.703397 | 0.789907 | -0.311403 | 0.216399 |
| 3 | 381.320267 | 0.905678 | -1.077174 | 0.590494 |
| 4 | 411.641891 | 0.768072 | -2.893633 | 0.274820 |
| 5 | 367.079610 | 2.619380 | 1.472211 | -0.400249 |

### 7.2 后续验证步骤

1. 无噪声时以理论响应乘任意非零复尺度。先检查真值处式 (5) 的分数是否为 1，再独立搜索，区分模型符号错误与搜索失误。
2. 测试非连续编号、空集合、近周期边界、圆周点与已知等价方向。遇到并列峰时保留歧义信息。
3. 在分解输出上统计参数误差。仅对检出且成功提取的真路径算条件 RMSE，另报漏检、虚警、提取失败和参与统计的样本数。不得使用真值选择候选峰。
4. 相位周期误差取 $\arg\exp(j(\widehat\phi-\phi))$。RIS 还应报告未折叠的方向余弦误差，防止圆周等价方向被周期指标掩盖。时延用物理差值，跨周期错误单列记录。

对每个参数的有效比较集合 $\mathcal I$，以对应误差 $e_i$ 计算 $\mathrm{RMSE}=\sqrt{\sum_{i\in\mathcal I}e_i^2/|\mathcal I|}$。集合为空时记为未定义。参数精度及错误谱峰发生率仍待独立实验确认。

## 8. MATLAB R2022a 实现及诊断

[统一入口](../src/estimate_parameters.m) 仅使用末轮完整因子、反射配置、检出编号和公开的系统参数。main 保存 params、music_info 和 music_seconds，原 core_seconds 仍只计分解。params.valid 标记四项均可用的路径。active_ids 保留分解阶段的判决，未检出列保持 NaN，单项失败保留其余可用结果。

- 一维网格按区间长度向上取整分段。用 fminbnd 在粗峰两侧一个网格内按偏移量精化，并比较区间端点、粗峰与精化结果。UE 用周期延拓，容差为 1e-8 rad。时延含第一跳下界，排除周期上界，精化容差为 1e-6 ns。info.ue 和 info.delay 保存粗峰、最终分数和退出标志，时延诊断用 ns。
- [二维搜索](../src/estimate_ris_phase.m) 在网格内比较八邻域，在圆周比较相邻点，再跨两种采样复查近邻。按分数降序保留至多三个相距超过两倍步长的候选点。圆盘是闭集，圆周也参与竞争。少于三峰时其余位置记 NaN。
- 每峰分别使用 fmincon 的 SQP，在闭单位圆盘内优化式 (6) 的归一化残差。最优性容差 1e-10，步长及约束容差 1e-12。令 y 为单位化估计列，h 为候选，J 为 h 对两个实方向余弦的雅可比，e 为消去尺度后的残差。由 h 与 e 正交，复尺度导数项消失，梯度为

$$
\nabla\|\mathbf e\|^2=-2\operatorname{Re}\{(\widehat\alpha J)^{\mathsf H}\mathbf e\}. \tag{22}
$$

若返回点超出圆盘不超过 $10^{-8}$，投回圆周再评价。更大的不可行偏差或非有限坐标退回起点。每个起点和其精化结果取残差较小者，最终按最高分数选峰。非正退出标志保留供复核，有限可行结果不等于已证明收敛。多个起点可能收敛到同一方向。三峰搜索不保证取得全局最优。

### 自检与历史观测对比

[自检](../experiments/verify_music.m) 覆盖任意复尺度、非连续列、空集合、周期接缝、时延下界、圆周点和零因子。依赖 MATLAB Optimization Toolbox。尚无 MATLAB 实测结论。

[历史实验入口](../experiments/run_music_comparison.m) 加载 results/ard_20270101_005205_550 的 settings.mat 和 trial_001.mat 至 trial_125.mat，核对种子重放的 Y 和 Omega，取 S 末行，调用正式能量判决。无需重跑分解。统计前先完成选峰，真值只用于评价。

- paths.csv 保存所有候选路径的状态、估计量与误差；peaks.csv 按粗峰排序保存各起点、精化坐标、谱值、退出标志及最终选峰。timing.csv 只统计参数提取。逐样本 MAT 保留完整诊断，留在本地。
- summary.csv 按场景和 SNR 汇总。三个相位误差按弧度折叠，时延和等效总距离分别用 ns 和 m。方向误差为未折叠方向余弦二维欧氏距离。coarse_error、single_error、uv_error 分别对应第一粗峰、仅精化第一峰以及全部候选择优，均由同一次搜索取得。
- peak_changed 统计获胜起点并非第一粗峰的次数。peak_mismatch_rate 是候选内的选峰偏差率：若另一个精化候选最接近真方向，严格优于已选方向且两者相距超过两个网格步长，记一次偏差。它不能发现所有候选都偏离真方向的情况。另报方向误差超过 0.1 的比例，仅作诊断。两项均不参与推断。无可评分样本时比例记为 NaN。
