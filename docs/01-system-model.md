# 同步下行多 RIS 观测

每条反射路径对应一个 RIS，物理编号从 1 到 L。每个试验至少一条路径存在。BS 和 UE 均沿 y，RIS 平行 xOz。设 $\mathbf v_{P,l}=(\mathbf p_l-\mathbf p_P)/d_{P,l}$，$d_{P,l}=\|\mathbf p_l-\mathbf p_P\|$，$P=B,U$，$q=2\pi d_{\rm ant}/\lambda$。

$$
\phi_{P,l}=qv_{P,l,y},\quad
\phi_{l,i}=-q(v_{B,l,i}+v_{U,l,i}),\quad i=x,z,\qquad
\tau_l=(d_{B,l}+d_{U,l})/c.
$$

两跳增益为 $\rho_l=\beta_0(d_{B,l}d_{U,l})^{-\alpha/2}e^{j(\psi_{B,l}+\psi_{U,l})}$。两跳相位独立均匀。配置响应为 $\mathbf b_l=\Omega_l^{\mathsf T}(\mathbf a_z\otimes\mathbf a_x)$，x 下标最快。按真实有效集合合成

$$
H_{g,k}=\sum_{l\in\mathcal A}\rho_l b_{l,g}e^{-j2\pi k\Delta f\tau_l}
\mathbf a_{U,l}\mathbf a_{B,l}^{\mathsf T},\qquad k=0,\ldots,K-1.
$$

导频满足 $XX^{\rm H}=T I$。接收矩阵右乘 $X^{\rm H}/T$ 后按 UE、BS、配置、频率排列。解扩前复噪声方差是解扩后方差的 T 倍。解扩后按整个无噪声张量的平均功率和目标总 SNR 设置方差。
