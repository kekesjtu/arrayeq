# 两种加载的精确场与标量响应

[Green 方法](../solder-green.md) · [面内传播](lateral.md) · [厚向传播](axial.md)

## 1　几何、温差和守恒

以母球半径 $R=D/2$ 为长度单位。定义

$$
t=\frac HD,\quad d=\frac Dp,\quad \ell=\frac1d,\quad c=\sqrt{(1-t)(1+t)},\quad
f_0=\frac{\pi d^2}{4},\qquad m=1-\frac{t^2}{3}.
$$

全胞 $\Omega=(-\ell,\ell)^2\times(-t,t)$ 的体积 $V_c=8\ell^2 t$。焊料 $\Omega_s=\Omega\cap\{|X|<1\}$ 的指示函数为 $\chi$，球带界面记 $\Gamma$。截面半径 $r(z)=\sqrt{1-z^2}$，因而焊料体积分数 $f=V_c^{-1}\int_{-t}^t\pi(1-z^2)\,dz=f_0m$。上下接触半径为 $Rc$。

用 $\alpha=x,z$ 表示加载方向，半边长 $L_x=L_y=\ell,L_z=t$。在 $X_\alpha=\pm L_\alpha$ 定温，其余四面绝热。设 $T_\alpha=X_\alpha+u_\alpha$，则物理温度为

$$
T_{\rm phys}(R X)=\frac{T_h+T_c}{2}+
\frac{T_h-T_c}{2L_\alpha}\, T_\alpha(X).
$$

物理热流为 $-k\nabla T_{\rm phys}$。规定 $Q$ 是热端流入的正功率。令 $s_\alpha=2RL_\alpha$，$A_\alpha=p^2H/s_\alpha$，则 $k_\alpha=Q s_\alpha/[A_\alpha(T_h-T_c)]$。面内的上、下盖板绝热，厚向的上、下盖板定温。这个边界差异决定了高度展开的零模和接触区行为。

$$
\kappa=\frac{k_s}{k_b}=1+\delta,\quad
\lambda=\frac1\kappa,\quad\beta=\frac{\delta}{2+\delta}=\frac{1-\lambda}{1+\lambda},\quad
r_\beta=1-\beta=\frac{2\lambda}{1+\lambda}.
$$

## 2　从弱式消去温度

以下省略方向下标。在 $V=\{v\in H^1(\Omega):\operatorname{Tr}_{X_\alpha=\pm L_\alpha}v=0\}$ 上取内积 $(v,w)=\int_\Omega\nabla v\cdot\nabla w$。定温边界有正面积，故 Poincaré 不等式保证完备性。令

$$
(b,v)=\int_{\Omega_s}\partial_\alpha v,\qquad
(Av,w)=\int_{\Omega_s}\nabla v\cdot\nabla w .
$$

由 Riesz 表示和 Cauchy–Schwarz 不等式，$b\in V$，$A=A^*$ 且 $0\le A\le I$。场方程为 $\int_\Omega(1+\delta\chi)(e_\alpha+\nabla u)\cdot\nabla v=0$。温度连续来自 $H^1$，绝热壁和界面法向通量连续是自然条件。因 $\int_\Omega\partial_\alpha v=0$，

$$
(I+\delta A)u=-\delta b,\qquad u=-\delta(I+\delta A)^{-1}b .
$$

双线性型下界为 $\|v\|_V^2$，解唯一。分别用 $u$ 测试和对全胞积分，得

$$
\begin{aligned}
K_\alpha=\frac{k_\alpha}{k_b}
&=\frac1{V_c}\min_{v\in V}\int_\Omega(1+\delta\chi)|e_\alpha+\nabla v|^2\\
&=\frac1{V_c}\int_\Omega(1+\delta\chi)(1+\partial_\alpha u)\\
&=1+\delta f+\delta(b,u)/V_c\\
&=\boxed{1+\delta f-\frac{\delta^2}{V_c}(b,(I+\delta A)^{-1}b)}.
\end{aligned}
$$

第一行乘 $k_b R^3 V_c[(T_h-T_c)/s_\alpha]^2$ 即 $Q(T_h-T_c)$。无源和四面绝热给出沿加载方向各整截面的总流量相同。第二行可直接提取标量，避开接触线上可能奇异的法向导数。

## 3　谱测度、反差重求和与高反差主项

记 $P v=\nabla v|_{\Omega_s}$，$e=e_\alpha|_{\Omega_s}$，矢量配对 $(\ ,\ )_s$ 为焊料内的体积分。则 $A=P^*P,\ b=P^*e,\ B=PP^*$。在焊料中 $E=e+Pu$ 满足 Lippmann–Schwinger 方程 $(I+\delta B)E=e$。令 $E_B$ 为 $B$ 的谱投影，

$$
K_\alpha=1+\delta f_0 Z_\alpha,\quad
Z_\alpha=\frac{(e,(I+\delta B)^{-1}e)_s}{f_0V_c}
=\int_{[0,1]}\frac{d\nu_\alpha(s)}{1+\delta s},\qquad
d\nu_\alpha(s)=\frac{(e,E_B(ds)e)_s}{f_0V_c}.
$$

$\int d\nu_\alpha=m$。$A,b$ 的同一归一化给 $d\mu_\alpha=s\,d\nu_\alpha$，故 $M_{\alpha,j}=(b,A^j b)/(f_0 V_c)=\int s^{j+1}d\nu_\alpha$。精确 $Z_\alpha$ 有 Stieltjes 表示。Jensen 不等式和割线给出

$$
\frac{m}{1+\delta M_{\alpha,0}/m}\le Z_\alpha
\le m-\frac{\delta M_{\alpha,0}}{1+\delta}.
$$

$B$ 的零谱质量在 $d\mu_\alpha$ 中不可见。由正交投影，

$$
G_\alpha=\nu_\alpha(\{0\})
=\frac{\|\Pi_{\ker P^*}e\|^2_s}{2\pi t}
=\frac{\inf_{v\in V}\int_{\Omega_s}|e_\alpha+\nabla v|^2}{2\pi t}.
$$

- 面内取支撑在 $r<\ell$、焊料上等于 1 的光滑截断 $\xi$，用 $v=-x\xi$ 得 $G_x=0$，且 $K_x$ 在固定 $d<1$ 时有有限高反差极限。
- 厚向 $G_z=G_*(t)>0$。给定焊料内端面零迹的扰动，先用 $r/r(z)$ 拉直边界，在外部作带截断的径向反射再映回。固定 $0<t<1$ 时映射和逆映射在所用区域为 Lipschitz，延拓保持端面零迹。因此只在焊料内最小化即可，球带上的绝热条件仅属于这个极限子问题。$G_*$ 与节距无关，保留半径 $c$ 的直柱给出 $G_*\ge c^2$。

厚向延拓还给出正谱的间隔。若延拓的梯度范数常数为 $C_E$，对 $v\perp\ker P$，最小范数性质给 $\|v\|\le C_E\|Pv\|$，故正谱支撑于 $[\gamma,1]$，$\gamma=C_E^{-2}>0$。从而

$$
K_z=1+\delta f_0G_*+f_0\int_{s>0}\frac{\delta}{1+\delta s}\,d\nu_z(s).
$$

固定几何时最后一项趋于 $f_0\int_{s>0}s^{-1}d\nu_z(s)$。当 $c\downarrow0$，不能把该固定几何展开当成一致公式。

若按 $\delta$ 直接展开，统一收敛条件为 $|\delta|\|A\|<1$。改用 $\rho=(\sqrt\kappa-1)/(\sqrt\kappa+1)$，由 Poisson 核有

$$
\frac{1}{1+\delta s}=\frac{1}{\sqrt\kappa}
\left[1+2\sum_{j=1}^\infty\rho^j T_j(1-2s)\right].
$$

$T_j$ 是第一类 Chebyshev 多项式。以 $A$ 代入并作用于 $-\delta b$ 得参数温度场级数，截到 $N$ 次的 $V$ 范数误差不超过 $2\delta\|b\|\rho^{N+1}/[\sqrt\kappa(1-\rho)]$。用于 $Z_\alpha$ 时把 $\delta\|b\|$ 换为 $m$。厚向分出 $G_*$ 后可把 $[\gamma,1]$ 重标至 $[0,1]$，剩余反差比变为 $\kappa/(1+\delta\gamma)$，再乘 $1/(1+\delta\gamma)$。后文两方向的单列展开进一步利用几何结构。

## 4　盒 Green 函数与显式谱矩

在 $[-L,L]$ 取归一基

$$
D_j^L(s)=L^{-1/2}\sin\frac{j\pi(s+L)}{2L}\quad (j\ge1),\qquad
N_j^L(s)=\sqrt{\frac{2-\mathbf1_{j=0}}{2L}}\cos\frac{j\pi(s+L)}{2L}\quad(j\ge0).
$$

加载方向取 $D$，另两方向取 $N$。三者的乘积为 $\phi_{\boldsymbol j}$，$\Lambda_{\boldsymbol j}=\sum_i(\pi j_i/(2L_i))^2$。混合边界的 $-\Delta$ 逆核无零特征值，

$$
\mathcal G_\alpha(X,Y)=\sum_{\boldsymbol j}
 \frac{\phi_{\boldsymbol j}(X)\phi_{\boldsymbol j}(Y)}{\Lambda_{\boldsymbol j}},\quad
b(X)=\int_\Gamma\mathcal G_\alpha(X,Y)n_\alpha\,dS_Y,\quad
Av(X)=\int_{\Omega_s}\nabla_Y\mathcal G_\alpha(X,Y)\cdot\nabla v(Y)\,dY .
$$

由散度定理，厚向端盘上的核为零，面内盖板的 $n_x=0$，故 $b$ 的面积分都只在球带上。一般的 $Av$ 仍有体积分。可先乘 $e^{-\epsilon\Lambda}$ 再取弱极限，$\nabla_X\nabla_Y\mathcal G$ 应按梯度投影理解，包含对角分布项。

唯一性使扰动关于加载坐标奇、另两个坐标偶。跨定温面奇反射、跨绝热面偶反射，获得周期 $(2\ell,2\ell,2t)$ 的扰动。厚向还满足 $x,y$ 互换对称，故球面上只需 $\cos(4j\varphi)$。固定面内加载方向时要保留 $\cos((2j+1)\varphi)$。转动 $90^\circ$ 后得到另一面内加载，$k_y=k_x$。

取 $q=\pi(i/\ell,j/\ell,n/t)$，复 Fourier 系数按全胞体积归一。对 $q\ne0$，

$$
\widehat b_q=-\frac{\mathrm i q_\alpha}{|q|^2}\widehat\chi_q,\qquad
\widehat{Av}_q=\sum_{r\ne0}\frac{q\cdot r}{|q|^2}\widehat\chi_{q-r}\,\widehat v_r .
$$

令 $h=|q_\perp|$。先对圆盘积分，再对 $J_1$ 和余弦展开，

$$
\begin{aligned}
\widehat\chi_q
&=\frac{f_0}{t}\int_0^t (1-z^2)
\frac{2J_1(h\sqrt{1-z^2})}{h\sqrt{1-z^2}}\cos(q_z z)\,dz\\
&=f_0\sum_{a,b\ge0}\frac{(-h^2/4)^a(-q_z^2)^b B_{t^2}(b+1/2,a+2)}
{2t\,a!(a+1)!(2b)!}.
\end{aligned}
$$

零自变量的比值取 1。未正则化不完全 beta 函数 $B$ 的第二个参数为整数，展开后只剩有限个幂积分。每个固定 $q$ 的内级数绝对收敛，大波数时直接求和会严重相消。令 $M_\alpha=f_0M_{\alpha,0}$，则

$$
K_\alpha=1+\delta f-\delta^2 M_\alpha+O(\delta^3),\qquad
M_\alpha=\sum_{q\ne0}\frac{q_\alpha^2}{|q|^2}|\widehat\chi_q|^2,\qquad
\boxed{2M_x+M_z=f(1-f)} .
$$

最后一式来自 Parseval 和 $\chi^2=\chi$。更高矩在两端向量 $\widehat\chi_q q_\alpha/|q|$ 间插入 $j$ 次核 $(q\cdot r)\widehat\chi_{q-r}/(|q||r|)$。正交截断强收敛，核范数不超过 1，保证每个固定矩收敛。多重和按投影极限理解。

## 5　由体源转到真实球带

半胞取 $0<z<t$，$\Gamma_+$ 为上半带，$dS=d\varphi\,dz$。取归一配对 $[a,b]=(\pi t)^{-1}\int_{\Gamma_+}ab\,dS$。$g=n_\alpha$ 从焊料指向基体。半胞核 $\mathcal G_+$ 由全胞核对源高度 $z'$ 和 $-z'$ 的两项取差（厚向）或取和（面内）。

令 $P_s,P_{b,\square}$ 是两相关于扰动的外法向 Dirichlet-to-Neumann 映射。各自的外法向相反，外壁保留原扰动边界。两算子由最小调和延拓的能量定义。面内限在奇 $x$ 子空间。单层迹 $S_\square=(P_s+P_{b,\square})^{-1}$ 的积分测度为 $dS$。令 $w=-u|_{\Gamma_+}$，由法向热流连续得

$$
(\kappa P_s+P_{b,\square})w=\delta g,\qquad Z_\alpha=m-[g,w].
$$

第二式来自对 $\partial_\alpha u$ 的分部积分。令 $L_\square=I-2 S_\square P_s$，$\sigma=S_\square^{-1}w$。Green 表示与焊料侧跳跃关系给 $S_\square P_s=\tfrac12 I+\mathcal K$，其中 $\mathcal K$ 为源法向导数的主值双层算子。于是

$$
\begin{aligned}
\sigma&=\delta(g-P_s w)=2\beta(I-\beta L_\square^*)^{-1}g,\\
T_\alpha(X)&=X_\alpha-\int_{\Gamma_+}\mathcal G_+(X,Y)\sigma(Y)\,dS_Y,\\
w&=2\beta(I-\beta L_\square)^{-1}S_\square g .
\end{aligned}
$$

跨中面以相应奇偶性恢复全场。接触线按能量迹与对偶配对理解。$L_\square$ 在 $S_\square^{-1}$ 度量下自伴，谱在 $[-1,1]$，因为 $0\le P_s\le S_\square^{-1}$。对于 $0\le\beta<1$，逆可展开成几何级数，密度截至 $N$ 次的余量在 $S_\square$ 范数下不超过 $2\beta^{N+2}\|g\|_{S_\square}/(1-\beta)$。这是含参温度场的第二种精确级数。实际实现只计算两个标量。

## 6　守恒界和极限的检查

能量式给出正定性、导热率的一次齐次性、对两相导热率的单调性与凹性。固定比例同时缩放全部尺寸，$K_\alpha$ 不变。两方向满足 Reuss 和 Voigt 界

$$
\frac{1}{1-f+\lambda f}\le K_\alpha\le1+\delta f.
$$

下界用常通量试流，上界用线性试温。换成生产公式的 $x=K_x$、$Z=Z_z$，取 $h=1-(1-\lambda)f$，即 $xh\ge1,\ \lambda x\le\lambda+(1-\lambda)f,\ hZ\ge\lambda m,\ Z\le m$。程序允许 $64\epsilon_{\rm mach}$ 的绝对舍入余量，越界报错，无事后截值。

独立的几何界来自能量变分。厚向取截面等温给上界 $K_{z,U}=A_0 y/\operatorname{atanh}y$，$A_0=1+\delta f_0,\ y=t\sqrt{\delta f_0/A_0}$。均匀基体与贯通部分给下界 $1+\delta f_0G_*$。球内取守恒单位通量 $j_z=1/(\pi r_z^2),\ j_r=r r_z' j_z/r_z,\ r_z=\sqrt{1-z^2}$，通量与球面相切。Cauchy–Schwarz 积分得到

$$
K_z\ge 1+\delta f_0 G_*\ge 1+\frac{\delta f_0}{\tfrac34\operatorname{atanh}(t)/t+1/(4c^2)} .
$$

仅保留半径 $c$ 的直通柱另给 $G_*\ge c^2$。

薄层 $t\to0$ 时 $K_z\to1+\delta f_0$。面内用半径 $c$ 和 1 的两根直柱夹逼，得到正方阵圆柱的极限。固定有限反差，$d\to0$ 两方向均趋于 1。$d\uparrow1$ 或 $t\uparrow1$ 时可先把几何拉到固定盒，材料系数几乎处处收敛且一致椭圆。用两弱式相减并测试解之差得到能量收敛。固定有限反差的相切极限保持有限。高反差与小接触圆、窄隙的联合极限分别见[接触区](contact.md)和[窄隙区](narrow.md)。这些性质针对连续问题，有限投影另有截断和浮点误差。
