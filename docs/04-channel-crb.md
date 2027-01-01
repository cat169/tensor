# 固定基站因子矩阵 B 的多 RIS 信道参数 CRB 推导

本文针对同步下行、无直达路径的四阶观测模型，推导每条有效 RIS 路径的传播时延、用户端空间相位及 RIS 两个复合空间相位的联合 Cramér–Rao 下界（CRB）。基站因子矩阵、反射配置和导频已知，各路径复增益未知。

采用确定性参数模型。给定真实有效路径集合，四个信道参数作为局部独立的实参数，不施加额外的几何约束。该下界衡量正确识别路径条件下的局部估计精度，不计入漏检、虚警或选错谱峰的概率，也不使用变分后验协方差。

## 1. 正交导频预处理与观测模型

设真实有效 RIS 编号按升序排列为 $\mathcal A=\{l_1,\ldots,l_R\}$，其中 $R\ge 1$。以下用 $l$ 表示物理编号，用 $i$ 表示该路径在有效集合中的顺序。已知 $\mathbf B$ 的第 $l$ 列记为 $\mathbf a_{B,l}$，对应的反射配置响应另记为 $\mathbf b_l$。

第 $g$ 个配置、第 $k$ 个子载波的接收矩阵满足

$$
\mathbf Y_{g,k}=\mathbf H_{g,k}\mathbf X+\mathbf W_{g,k},
\qquad \mathbf X\mathbf X^{\mathrm H}=E_p\mathbf I_{N_B}.
\tag{1}
$$

设原始噪声元素独立服从 $\mathcal{CN}(0,\sigma_w^2)$。导频预处理后有

$$
\widetilde{\mathbf Y}_{g,k}
=\frac{\mathbf Y_{g,k}\mathbf X^{\mathrm H}}{E_p}
=\mathbf H_{g,k}+\mathbf N_{g,k}.
\tag{2}
$$

对任意接收天线，将对应的噪声行记作 $\mathbf w$，令 $\mathbf n_r=\mathbf w\mathbf X^{\mathrm H}/E_p$，则

$$
\mathbb E[\mathbf n_r^{\mathrm H}\mathbf n_r]
=\frac{\sigma_w^2}{E_p^2}\mathbf X\mathbf X^{\mathrm H}
=\sigma^2\mathbf I_{N_B},\qquad
\sigma^2=\frac{\sigma_w^2}{E_p}.
\tag{3}
$$

下文 $\sigma^2$ 始终表示预处理后每个复噪声样本的方差。若仿真直接在预处理后加噪，使用该处实际设定的方差。

按 UE 天线、BS 天线、RIS 配置、子载波排列四阶张量，得到

$$
\mathcal Y=\sum_{l\in\mathcal A}\rho_l\,
\mathbf a_{U,l}\circ\mathbf a_{B,l}\circ\mathbf b_l\circ\mathbf d_l+\mathcal N.
\tag{4}
$$

其中 $\circ$ 表示外积。各响应保留物理幅度，复增益 $\rho_l$ 吸收与阵元、配置及子载波索引无关的复系数。

定义 $\mathbf n_m=[0,\ldots,m-1]^{\mathrm T}$，指数对向量逐元素计算。采用如下相位约定

$$
\begin{aligned}
\mathbf a_{U,l}&=\exp(j\mathbf n_{N_U}\varphi_{l,u}),\\
\mathbf a_{x,l}&=\exp(j\mathbf n_{N_x}\varphi_{l,x}),\quad
\mathbf a_{z,l}=\exp(j\mathbf n_{N_z}\varphi_{l,z}),\\
\mathbf b_l&=\boldsymbol\Omega_l^{\mathrm T}
(\mathbf a_{z,l}\otimes\mathbf a_{x,l}),\\
\mathbf d_l&=\exp(-j2\pi\Delta f\,\mathbf n_K\tau_l).
\end{aligned}
\tag{5}
$$

$\boldsymbol\Omega_l\in\mathbb C^{N_xN_z\times G}$ 使用普通转置。RIS 单元按 $x$ 轴索引优先排列。$\varphi_{l,x},\varphi_{l,z}$ 包含已知基站侧相位，若减去已知常数改用用户侧相位，局部导数及下界均不变。

按 MATLAB 列优先顺序向量化，令 $N=N_UN_BGK$，则

$$
\begin{aligned}
\mathbf s_l&=\mathbf d_l\otimes\mathbf b_l\otimes\mathbf a_{B,l}\otimes\mathbf a_{U,l},\\
\mathbf S&=[\mathbf s_{l_1},\ldots,\mathbf s_{l_R}],\quad
\boldsymbol\rho=[\rho_{l_1},\ldots,\rho_{l_R}]^{\mathrm T},\\
\mathbf y&=\operatorname{vec}(\mathcal Y)=\mathbf S\boldsymbol\rho+\mathbf n,\quad
\mathbf n\sim\mathcal{CN}(\mathbf0,\sigma^2\mathbf I_N).
\end{aligned}
\tag{6}
$$

## 2. 实参数向量与似然函数

按路径堆叠四个目标参数，时延单位为秒，相位单位为弧度。

$$
\boldsymbol\eta_l=[\tau_l,\varphi_{l,u},\varphi_{l,x},\varphi_{l,z}]^{\mathrm T},
\qquad
\boldsymbol\eta=[\boldsymbol\eta_{l_1}^{\mathrm T},\ldots,\boldsymbol\eta_{l_R}^{\mathrm T}]^{\mathrm T}.
\tag{7}
$$

将未知复增益拆成实部与虚部，构造 $6R$ 维实参数向量

$$
\boldsymbol\alpha=
\begin{bmatrix}\operatorname{Re}\boldsymbol\rho\\\operatorname{Im}\boldsymbol\rho\end{bmatrix},
\qquad
\boldsymbol\theta=
\begin{bmatrix}\boldsymbol\eta\\\boldsymbol\alpha\end{bmatrix}.
\tag{8}
$$

记 $\boldsymbol\mu=\mathbf S\boldsymbol\rho$，$\mathbf e=\mathbf y-\boldsymbol\mu$，$v=\sigma^2$。对数似然为

$$
\ell=-N\ln(\pi v)-\frac{\mathbf e^{\mathrm H}\mathbf e}{v}.
\tag{9}
$$

对实参数 $\theta_i$ 求导，令 $\mathbf g_i=\partial\boldsymbol\mu/\partial\theta_i$，得到

$$
\frac{\partial\ell}{\partial\theta_i}
=\frac{\mathbf g_i^{\mathrm H}\mathbf e+\mathbf e^{\mathrm H}\mathbf g_i}{v}
=\frac{2}{v}\operatorname{Re}(\mathbf g_i^{\mathrm H}\mathbf e).
\tag{10}
$$

再次求导并利用 $\mathbb E[\mathbf e]=\mathbf0$，得到 Fisher 信息矩阵（FIM）元素

$$
\begin{aligned}
J_{ij}
&=-\mathbb E\!\left[\frac{\partial^2\ell}{\partial\theta_j\partial\theta_i}\right]\\
&=-\frac{2}{v}\operatorname{Re}\mathbb E\!\left[
\left(\frac{\partial\mathbf g_i}{\partial\theta_j}\right)^{\mathrm H}\mathbf e
-\mathbf g_i^{\mathrm H}\mathbf g_j\right]\\
&=\frac{2}{v}\operatorname{Re}(\mathbf g_i^{\mathrm H}\mathbf g_j).
\end{aligned}
\tag{11}
$$

若噪声方差也未知，将其作为独立干扰参数。由式（9）和（10）可得

$$
\frac{\partial\ell}{\partial v}=-\frac Nv+\frac{\|\mathbf e\|_2^2}{v^2},
\qquad J_{vv}=\frac N{v^2},\qquad
J_{\theta_i v}=\frac{2}{v^2}\operatorname{Re}(\mathbf g_i^{\mathrm H}\mathbb E[\mathbf e])=0.
\tag{12}
$$

因此独立未知噪声方差不改变均值参数的等效信息。仿真若按样本信号功率设置噪声，计算条件下界时固定该样本的噪声方差。

## 3. 四个信道参数的解析导数

记 $\odot$ 为逐元素乘积。由式（5）得到

$$
\begin{aligned}
\dot{\mathbf d}_l&=-j2\pi\Delta f\,\mathbf n_K\odot\mathbf d_l,\\
\dot{\mathbf a}_{U,l}&=j\mathbf n_{N_U}\odot\mathbf a_{U,l},\\
\dot{\mathbf a}_{x,l}&=j\mathbf n_{N_x}\odot\mathbf a_{x,l},\qquad
\dot{\mathbf a}_{z,l}=j\mathbf n_{N_z}\odot\mathbf a_{z,l}.
\end{aligned}
\tag{13}
$$

各点号分别表示对相应时延或空间相位求导。反射配置矩阵固定，因此

$$
\begin{aligned}
\mathbf b_{l,x}'&=\frac{\partial\mathbf b_l}{\partial\varphi_{l,x}}
=\boldsymbol\Omega_l^{\mathrm T}(\mathbf a_{z,l}\otimes\dot{\mathbf a}_{x,l}),\\
\mathbf b_{l,z}'&=\frac{\partial\mathbf b_l}{\partial\varphi_{l,z}}
=\boldsymbol\Omega_l^{\mathrm T}(\dot{\mathbf a}_{z,l}\otimes\mathbf a_{x,l}).
\end{aligned}
\tag{14}
$$

将式（13）和（14）代入式（6）。每个目标参数仅改变所属路径的对应因子，基站响应已知且固定。

$$
\begin{aligned}
\frac{\partial\boldsymbol\mu}{\partial\tau_l}
&=\rho_l\,\dot{\mathbf d}_l\otimes\mathbf b_l\otimes\mathbf a_{B,l}\otimes\mathbf a_{U,l},\\
\frac{\partial\boldsymbol\mu}{\partial\varphi_{l,u}}
&=\rho_l\,\mathbf d_l\otimes\mathbf b_l\otimes\mathbf a_{B,l}\otimes\dot{\mathbf a}_{U,l},\\
\frac{\partial\boldsymbol\mu}{\partial\varphi_{l,x}}
&=\rho_l\,\mathbf d_l\otimes\mathbf b_{l,x}'\otimes\mathbf a_{B,l}\otimes\mathbf a_{U,l},\\
\frac{\partial\boldsymbol\mu}{\partial\varphi_{l,z}}
&=\rho_l\,\mathbf d_l\otimes\mathbf b_{l,z}'\otimes\mathbf a_{B,l}\otimes\mathbf a_{U,l}.
\end{aligned}
\tag{15}
$$

按式（15）从上至下组成 $\mathbf D_l\in\mathbb C^{N\times4}$。由 $\rho_l=\operatorname{Re}\rho_l+j\operatorname{Im}\rho_l$ 得到

$$
\frac{\partial\boldsymbol\mu}{\partial\operatorname{Re}\rho_l}=\mathbf s_l,\qquad
\frac{\partial\boldsymbol\mu}{\partial\operatorname{Im}\rho_l}=j\mathbf s_l.
\tag{16}
$$

全部导数矩阵为

$$
\mathbf D=[\mathbf D_{l_1},\ldots,\mathbf D_{l_R}],\qquad
\mathbf U=[\mathbf S,j\mathbf S],\qquad
\mathbf G=[\mathbf D,\mathbf U].
\tag{17}
$$

## 4. 联合 FIM 与未知复增益的消除

由式（11）写出完整 FIM

$$
\mathbf J_{\theta}=\frac{2}{\sigma^2}\operatorname{Re}(\mathbf G^{\mathrm H}\mathbf G)
=\begin{bmatrix}
\mathbf J_{\eta\eta}&\mathbf J_{\eta\alpha}\\
\mathbf J_{\eta\alpha}^{\mathrm T}&\mathbf J_{\alpha\alpha}
\end{bmatrix}.
\tag{18}
$$

记 $\mathbf C=\mathbf D^{\mathrm H}\mathbf S$，$\mathbf A=\mathbf S^{\mathrm H}\mathbf S$，引入实矩阵表示

$$
\mathcal R(\mathbf A)=
\begin{bmatrix}
\operatorname{Re}\mathbf A&-\operatorname{Im}\mathbf A\\
\operatorname{Im}\mathbf A&\operatorname{Re}\mathbf A
\end{bmatrix},\qquad
\mathbf T=[\operatorname{Re}\mathbf C,-\operatorname{Im}\mathbf C].
\tag{19}
$$

展开式（18）得到

$$
\mathbf J_{\eta\eta}=\frac{2}{\sigma^2}\operatorname{Re}(\mathbf D^{\mathrm H}\mathbf D),\quad
\mathbf J_{\eta\alpha}=\frac{2}{\sigma^2}\mathbf T,\quad
\mathbf J_{\alpha\alpha}=\frac{2}{\sigma^2}\mathcal R(\mathbf A).
\tag{20}
$$

由分块矩阵求逆公式，联合逆矩阵左上角等于以下 Schur 补的逆

$$
\mathbf J_{\rm eff}
=\mathbf J_{\eta\eta}
-\mathbf J_{\eta\alpha}\mathbf J_{\alpha\alpha}^{-1}\mathbf J_{\eta\alpha}^{\mathrm T}.
\tag{21}
$$

当 $\mathbf S$ 满列秩时，$\mathbf A$ 可逆。由实矩阵表示的乘法性质以及 $\mathbf T$ 恰为 $\mathcal R(\mathbf C)$ 的上半部分，有

$$
\begin{aligned}
\mathcal R(\mathbf A)^{-1}&=\mathcal R(\mathbf A^{-1}),\\
\mathbf T\mathcal R(\mathbf A)^{-1}\mathbf T^{\mathrm T}
&=\operatorname{Re}(\mathbf C\mathbf A^{-1}\mathbf C^{\mathrm H})\\
&=\operatorname{Re}\!\left[\mathbf D^{\mathrm H}\mathbf S
(\mathbf S^{\mathrm H}\mathbf S)^{-1}\mathbf S^{\mathrm H}\mathbf D\right].
\end{aligned}
\tag{22}
$$

定义复增益对应信号子空间的正交补投影矩阵

$$
\mathbf P_{\mathbf S}^{\perp}=\mathbf I_N-
\mathbf S(\mathbf S^{\mathrm H}\mathbf S)^{-1}\mathbf S^{\mathrm H}.
\tag{23}
$$

将式（20）与（22）代入式（21），得到

$$
\boxed{\mathbf J_{\rm eff}=
\frac{2}{\sigma^2}\operatorname{Re}
\left(\mathbf D^{\mathrm H}\mathbf P_{\mathbf S}^{\perp}\mathbf D\right)}.
\tag{24}
$$

该投影扣除了可由改变复增益解释的均值变化。所有有效路径共用一个投影矩阵。即使基站因子已知，各路径响应也未必正交，因此应保留不同路径之间的交叉信息块

$$
[\mathbf J_{\rm eff}]_{ij}^{(4\times4)}
=\frac{2}{\sigma^2}\operatorname{Re}
(\mathbf D_{l_i}^{\mathrm H}\mathbf P_{\mathbf S}^{\perp}\mathbf D_{l_j}).
\tag{25}
$$

## 5. 联合 CRB 与逐参数下界

若 $\mathbf J_{\rm eff}$ 正定，在通常正则条件下，局部无偏估计满足

$$
\boxed{
\operatorname{Cov}(\widehat{\boldsymbol\eta})
\succeq\mathbf C_\eta
=\mathbf J_{\rm eff}^{-1}
=\frac{\sigma^2}{2}
\left[\operatorname{Re}(\mathbf D^{\mathrm H}\mathbf P_{\mathbf S}^{\perp}\mathbf D)\right]^{-1}
}.
\tag{26}
$$

符号 $\succeq$ 表示两矩阵之差半正定。对第 $i$ 条有效路径，令 $m=4(i-1)$，则

| 参数 | 方差下界 | 单位 |
|---|---|---|
| $\tau_{l_i}$ | $[\mathbf C_\eta]_{m+1,m+1}$ | $\mathrm{s}^2$ |
| $\varphi_{l_i,u}$ | $[\mathbf C_\eta]_{m+2,m+2}$ | $\mathrm{rad}^2$ |
| $\varphi_{l_i,x}$ | $[\mathbf C_\eta]_{m+3,m+3}$ | $\mathrm{rad}^2$ |
| $\varphi_{l_i,z}$ | $[\mathbf C_\eta]_{m+4,m+4}$ | $\mathrm{rad}^2$ |

应先对完整等效 FIM 求逆，再提取所需元素。单独对角块求逆会忽略其他路径参数未知造成的信息损失。若有效信息矩阵奇异，常规联合逆下界不成立，不能把伪逆对角元直接解释为所有参数的有限方差下界。

## 6. 数值计算与核验

### 6.1 用薄 QR 分解计算投影

当前 $N=8\times8\times8\times30=15360$。五条路径全部有效时，$\mathbf S$ 为 $15360\times5$，$\mathbf D$ 为 $15360\times20$，完整 FIM 为 $30\times30$，等效 FIM 为 $20\times20$。

对 $\mathbf S=\mathbf Q\mathbf R_s$ 作薄 QR 分解，利用投影矩阵的厄米性和幂等性，得到

$$
\mathbf D_\perp=\mathbf D-\mathbf Q(\mathbf Q^{\mathrm H}\mathbf D),\qquad
\mathbf J_{\rm eff}=\frac{2}{\sigma^2}\operatorname{Re}(\mathbf D_\perp^{\mathrm H}\mathbf D_\perp).
\tag{27}
$$

这样无需显式构造 $N\times N$ 矩阵。

正式代码 channel_fim 使用总距离而非秒制时延，时延导数除以光速。主程序将距离方差除以光速平方后输出秒制方差。

### 6.2 时延尺度变换

为减小时延导数与相位导数的量级差异，可用无量纲时延相位 $\xi_l=2\pi\Delta f\tau_l$ 计算。令

$$
\mathbf L=\mathbf I_R\otimes\operatorname{diag}
\left((2\pi\Delta f)^{-1},1,1,1\right),\qquad
\boldsymbol\eta=\mathbf L\boldsymbol\zeta,
\tag{28}
$$

其中 $\boldsymbol\zeta$ 将每条路径的 $\tau_l$ 替换为 $\xi_l$。由链式法则

$$
\mathbf D_\zeta=\mathbf D\mathbf L,\quad
\mathbf J_\zeta=\mathbf L^{\mathrm T}\mathbf J_{\rm eff}\mathbf L,\quad
\mathbf C_\eta=\mathbf L\mathbf J_\zeta^{-1}\mathbf L^{\mathrm T}.
\tag{29}
$$

以下 MATLAB 片段假设 D 的时延列按秒求导，S 满列秩且缩放后的等效 FIM 正定。sigma2 为式（3）中的复噪声方差。

~~~matlab
%% 按路径缩放时延导数
R = size(S, 2);
scale = diag([1 / (2 * pi * delta_f), 1, 1, 1]);
L = kron(eye(R), scale);
D_scaled = D * L;

%% 消去所有路径的未知复增益
[Q, ~] = qr(S, 0);
D_perp = D_scaled - Q * (Q' * D_scaled);

%% 计算联合下界并恢复秒制时延
J_scaled = (2 / sigma2) * real(D_perp' * D_perp);
C_eta = L * (J_scaled \ L.');

%% 每行对应一条有效路径，列顺序为时延、UE、RIS x、RIS z
crb_by_path = reshape(diag(C_eta), 4, R).';
~~~

### 6.3 单路径解析核验

当 $R=1$，令 $E_s=\|\mathbf s_l\|_2^2$。投影相当于从时延导数中减去子载波平均索引对应的分量，从 UE 相位导数中减去阵元平均索引对应的分量。利用

$$
\frac1m\sum_{n=0}^{m-1}\left(n-\frac{m-1}{2}\right)^2=\frac{m^2-1}{12},
\tag{30}
$$

可知这两列投影导数分别与其余列正交。若联合信息非奇异，则

$$
\operatorname{CRB}(\tau_l)
=\frac{6\sigma^2}{|\rho_l|^2 E_s(2\pi\Delta f)^2(K^2-1)},\quad
\operatorname{CRB}(\varphi_{l,u})
=\frac{6\sigma^2}{|\rho_l|^2 E_s(N_U^2-1)}.
\tag{31}
$$

其中 $E_s=N_UN_BK\|\mathbf b_l\|_2^2$ 假设基站和用户导向向量各元素均为单位模。RIS 两个相位经配置压缩后通常仍存在耦合，需保留对应的二维信息块。

### 6.4 仿真统计口径

- 理论 CRB 使用每次试验的真实有效集合、真实参数、真实复增益、实际配置矩阵和生成噪声所用方差。代入估计值只能得到估计的信息矩阵或下界近似。
- 使用物理尺度，或将信号幅度和噪声标准差同时除以相同的固定尺度。不要直接将归一化后的因子幅度与物理噪声方差混用。
- 对同一参数的同一批有效路径，MSE 对应逐样本方差下界的算术平均，RMSE 对应平均下界开平方。时延由秒换为纳秒时，方差乘 $10^{18}$，标准差乘 $10^9$。
- 相位下界具有局部意义。比较时应注明相位误差是否按周期折返，并单独报告路径检测失败及大误差样本。仅保留成功检测样本会引入选择效应。
- 实现核验可依次比较中心差分与式（15）、显式 Schur 补与式（27）、单路径数值下界与式（31）。
