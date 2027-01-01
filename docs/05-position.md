# 多 RIS 三维定位与位置误差下界

同步下行，无直达路径。基站和 RIS 坐标、阵列朝向、导频及反射配置已知。估计只读取去掉 ue_position、path_status、snr_db 的 cfg。理论评价使用真实有效集合。所有距离以米计，相位以弧度计。

## 1. 观测与公共初值

沿用 estimate_parameters 的全长行向量。按 params.active_ids 取列，保留原始 RIS 编号。令 $a=2\pi\,\mathrm{spacing}/\mathrm{wavelength}$，第 $l$ 个 RIS 的坐标为 $\mathbf p_l$，基站为 $\mathbf p_B$。记

$$
b_l=\|\mathbf p_B-\mathbf p_l\|,\quad
\mathbf v_l=(\mathbf p_B-\mathbf p_l)/b_l,\quad
r_l=\|\mathbf p-\mathbf p_l\|,\quad
\mathbf u_l=(\mathbf p-\mathbf p_l)/r_l .
$$

张量前端输出时延（秒）、UE 相位和两个 RIS 复合相位。将时延乘光速后，模型为

$$
\mathbf h_l(\mathbf p)=
[b_l+r_l,-a u_{l,y},a(v_{l,x}+u_{l,x}),a(v_{l,z}+u_{l,z})]^{\mathrm T}.
$$

用 MUSIC 已选定的物理分支扣除已知偏移。由三个相位得到方向估计，归一化以满足单位长度。由总距离减去第一跳得到第二跳长度。

$$
\mathbf t_l=[\hat\varphi_{l,x}/a-v_{l,x},-\hat\varphi_{l,u}/a,
\hat\varphi_{l,z}/a-v_{l,z}]^{\mathrm T},\quad
\hat r_l=c\hat\tau_l-b_l,\quad
\hat{\mathbf p}_l=\mathbf p_l+\hat r_l\mathbf t_l/\|\mathbf t_l\|.
$$

position_geometry 返回各列及算术平均 $\mathbf p^{(0)}$。这个平均值同时作为两种迭代方法的初值。误选周期分支可能使初值偏离真值。

## 2. 两种非线性最小二乘

用观测减模型构造每径四维残差 $\mathbf e_l$。距离直接相减，三个相位差取 $\arg\exp(j\Delta\varphi)$。按路径堆叠为 $\mathbf e$。两个求解器均从同一点调用 lsqnonlin，无需相互调用。

**普通 NLS** 使用固定单位换算。方向余弦误差乘第二跳估计距离，近似对应横向位移。以米为单位等权求和，未采用噪声统计权重。

$$
\hat{\mathbf p}_{N}=\arg\min_{\mathbf p}\sum_l
\|\operatorname{diag}(1,\hat r_l/a,\hat r_l/a,\hat r_l/a)\mathbf e_l\|^2 .
$$

**FIM 加权 NLS** 直接使用原始米与弧度残差，不能再乘上述换算矩阵。按[信道 CRB 推导](04-channel-crb.md)的式（6）构造检出路径响应矩阵。由物理观测联合求解

$$
\hat{\boldsymbol\rho}=\arg\min_{\boldsymbol\rho}
\|\mathbf y-\hat{\mathbf S}\boldsymbol\rho\|^2.
$$

式（15）的时延导数除以 $c$ 得总距离导数。令 $\mathbf D_m$ 为转换后的均值导数，则

$$
\mathbf J_m=\frac{2}{\sigma^2}\operatorname{Re}
(\mathbf D_m^{\mathrm H}\mathbf P_{\mathbf S}^\perp\mathbf D_m),\qquad
\hat{\mathbf p}_W=\arg\min_{\mathbf p}\mathbf e^{\mathrm T}\hat{\mathbf J}_m\mathbf e .
$$

在估计参数与 LS 增益处计算一次权重并固定。使用分解返回的物理噪声方差，公共尺度在权重归一化时抵消。令 $\hat{\mathbf J}_m=\mathbf V\boldsymbol\Lambda\mathbf V^{\mathrm T}$，求解器残差为
$\sqrt{\boldsymbol\Lambda/\lambda_{\max}}\mathbf V^{\mathrm T}\mathbf e$。
公共缩放不改变最优解。保留跨路径相关性。要求响应矩阵满列秩且存在正信息方向。漏检、虚警或错误峰值会使模型失配，此时权重不保证最优。

## 3. 理论位置 CRB 与 PEB

用真实有效编号、真值参数、真实增益和解扩后复噪声方差计算 $\mathbf J_m$。真实增益仅用于确定信息矩阵的取值点，仍按未知干扰参数消除。这里采用已知路径集合的条件下界。

由 $dr_l=\mathbf u_l^{\mathrm T}d\mathbf p$ 和商法则，

$$
d\mathbf u_l=\frac{\mathbf I-\mathbf u_l\mathbf u_l^{\mathrm T}}{r_l}d\mathbf p,\quad
\mathbf T_l=\frac a{r_l}(\mathbf I-\mathbf u_l\mathbf u_l^{\mathrm T}),\quad
\mathbf H_l=\begin{bmatrix}
\mathbf u_l^{\mathrm T}\\
-\mathbf e_y^{\mathrm T}\mathbf T_l\\
\mathbf e_x^{\mathrm T}\mathbf T_l\\
\mathbf e_z^{\mathrm T}\mathbf T_l
\end{bmatrix}.
$$

这里 $\mathbf e_x,\mathbf e_y,\mathbf e_z$ 是坐标单位向量。按相同编号纵向堆叠 $\mathbf H_l$。由链式法则，位置得分等于信道参数得分左乘 $\mathbf H^{\mathrm T}$，故

$$
\mathbf J_p=\mathbf H^{\mathrm T}\mathbf J_m\mathbf H,\qquad
\mathbf C_p=\mathbf J_p^{-1},\qquad
\mathrm{PEB}=\sqrt{\operatorname{tr}\mathbf C_p}.
$$

位置矩阵秩不足时返回无穷大 PEB。该界针对局部无偏估计，不涵盖离散路径判决错误。


## 4. 正式接口

~~~matlab
initial = position_geometry(est, cfg);
p_nls = position_nls(est, initial, cfg);
J_est = channel_fim(est, Omega, cfg);
p_wnls = position_wnls(est, initial, J_est, cfg);
J_true = channel_fim(truth, Omega, cfg);
[peb, C, H] = position_peb(J_true, truth.active_ids, sim.ue_position, cfg);
~~~

每个场景与信噪比分组，定位误差和 PEB 均按平方平均后开方。无解时保留 NaN，同时记录无效数。非正退出标志保留返回点与标志。
