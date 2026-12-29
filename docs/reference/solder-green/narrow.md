# X16 的窄隙分支

[Green 方法](../solder-green.md) · [面内常规区](lateral.md) · [参考面制表](../../../tools/green/lateral.py) · [窄隙求值](../../../src/solder/green/narrow.rs)

先导出理想导体与相切极限的尺度，再给出六个参考截面之间的数值延拓。前五节讨论连续问题，后续的有限阶拼接是工程近似。

## 1. 联合渐近式

固定 $0<t<1$。记 $\eta=\sqrt{\ell^2-1}$，$\lambda=k_b/k_s$，$\psi=\Gamma'/\Gamma$。对本题真实正方形单胞，当 $\eta\downarrow0,\ \lambda\downarrow0$，有

$$
\boxed{K(t,d,\lambda)=\frac{\pi}{t}
\left[-\log\eta+\psi(1/2)-\psi(1/2+\lambda/\eta)\right]+C(t)+o(1).}
$$

$K$ 的第三个参数在本章写作 $\lambda$。常数 $C(t)$ 由一个与路径无关的外区能量给出。这里的 $o(1)$ 是**绝对余量**，在固定层高下允许比值 $\lambda/\eta$ 趋于零、有限正数或无穷大。未给出有效的统一收敛速率，也没有声称该余量在 $t\to0$ 时仍然一致。

本章给出本几何下的能量论证。局部窄隙和半空间问题有 [Batchelor 与 O'Brien 的早期处理](https://doi.org/10.1098/rspa.1977.0100)，近接触球的 digamma 结构也出现在其他物理问题中。以下将其与方胞的非奇异余部及实际 $K$ 的归一化连接起来。

## 2. 精确的能量分离

取半胞 $D_\ell=(0,\ell)\times(-\ell,\ell)\times(-t,t)$，焊料半域为 $S$，基体为 $B_\ell$。把温度除以 $\ell$，在 $x=0,\ell$ 分别取 0、1，记为 $V$。则

$$
4t K=\min_V \left(\int_{B_\ell}|\nabla V|^2+\lambda^{-1}\int_S|\nabla V|^2\right).
$$

取 $\lambda=0$ 表示限制 $V=0$ 在 $S$ 内。记 $\rho=\sqrt{y^2+z^2}$，选固定 $0<b<\min(t,1)/2$，$X(\rho)=\sqrt{1-\rho^2}$，$h(\rho)=\ell-X(\rho)=(\eta^2+\rho^2)/(\ell+X(\rho))$。构造函数

$$
P_\ell=\frac{(x-X(\min(\rho,b)))_+}{\ell-X(\min(\rho,b))},\qquad
R_\ell=\nabla P_\ell-
\mathbf1_{\{\rho<b,\,X(\rho)<x<\ell\}}\frac{e_x}{h(\rho)} .
$$

它在整个金属内为零，且 $R_\ell$ 在窄隙内无 $x$ 分量。在 $\rho<b$ 的每一条母线上，横向能量不超过 $C\rho^2/h$，故 $R_\ell$ 零延拓后强收敛于 $L^2$ 中的 $R_1$。可先在 $\rho>\epsilon$ 用支配收敛，再用 $C\epsilon^2$ 控制小圆盘。

置 $\epsilon=\max(\eta,\lambda)$，$\alpha=\eta/\epsilon,\ \gamma=\lambda/\epsilon$，并令 $\phi=V-P_\ell$，$u(y,z)=\phi(X(\rho),y,z)$。在隙内 $\phi(\ell,y,z)=0$。对每条水平母线配方，将实际温度梯度的轴向能量分成 $(1-u)^2/h$ 和余项

$$
D_\ell(\phi)=\int_{\rho<b}\int_{X(\rho)}^\ell
\left|\partial_x\phi+\frac{u}{h}\right|^2\,dx\,dy\,dz\ge0 .
$$

全能量因而可写为 $J_{\eta,\epsilon}$ 加以下泛函的下确界，

$$
\begin{aligned}
J_{\eta,\epsilon}&=\int_{\epsilon<\rho<b}\frac{dy\,dz}{h},\\
\mathcal I_{\eta,\lambda}(\phi)
&=\int_{B_\ell\setminus\{\rho<b\}}|\nabla\phi+R_\ell|^2
 +\int_{B_\ell\cap\{\rho<b\}}|\nabla_{y,z}\phi+(R_\ell)_{y,z}|^2 + D_\ell(\phi)\\
&\quad+\lambda^{-1}\int_S|\nabla\phi|^2
+\int_{\rho<\epsilon}\frac{(1-u)^2}{h}\,dy\,dz
+\int_{\epsilon<\rho<b}\frac{u^2-2u}{h}\,dy\,dz .
\end{aligned}
$$

特意在 $\rho<\epsilon$ 保留整个平方，允许 $\lambda\gg\eta$ 而不把两个大对数分别求极限。积分可显式完成，

$$
\begin{aligned}
J_{\eta,\epsilon}&=2\pi\left[\ell\log\frac{\ell-X(b)}{\ell-X(\epsilon)}
-(X(\epsilon)-X(b))\right]\\
&=4\pi\log(1/\epsilon)-2\pi\log(1+\alpha^2)+c_b+o(1),\\
c_b&=2\pi[\log(2(1-X(b)))-(1-X(b))].
\end{aligned}
$$

余量对 $0\le\alpha\le1$ 一致。

## 3. 外区与内区的极限泛函

外区只剩

$$
E_b(t)=\inf_{\substack{\phi\in H^1(D_1),\ \phi=0\ {\rm in}\ S\\
\phi|_{x=0,1}=0}}\int_{B_1}|\nabla\phi+R_1|^2 .
$$

内区以 $(y,z)=\epsilon p$、$x=X(\epsilon |p|)-\epsilon Y$ 放大焊料一侧，极限域为 $\mathbb H=\{(p,Y):Y>0\}$。下式中 $r=|p|$，$w$ 在面积分中指其边界迹。取 $w\in\dot H^1(\mathbb H)\subset L^6(\mathbb H)$，即有限能量且按 $L^6$ 固定常数。定义

$$
\mathcal J_{\alpha,\gamma}(w)=
\frac1\gamma\int_{\mathbb H}|\nabla w|^2
+2\int_{r<1}\frac{(1-w)^2}{\alpha^2+r^2}\,dp
+2\int_{r>1}\frac{w^2-2w}{\alpha^2+r^2}\,dp .
$$

当 $\gamma=0$ 只允许 $w=0$。当 $\alpha=0$ 保留第一面积分的有限性约束。取任意收敛参数子列 $(\alpha,\gamma)\to(\alpha_*,\gamma_*)$，其中 $\max(\alpha_*,\gamma_*)=1$，则

$$
\lim\left(\inf_\phi\mathcal I_{\eta,\lambda}(\phi)\right)=E_b(t)+
\inf_w\mathcal J_{\alpha_*,\gamma_*}(w).
$$

这里的左边表示沿该子列的最小值极限。下面分别论证下界和上界。

### 3.1. 紧性与下界

先取焊料中半径 $O(\epsilon)$ 的光滑试函数，若 $\lambda<\eta$ 可直接取零。$\lambda\ge\eta$ 时让它在最小圆盘内等于 1。在隙内对 $x$ 作线性延拓即可给出一致上界。唯一负项由固定半球带的 Poincaré 和迹不等式控制，

$$
\left|\int_{L\epsilon<\rho<b}\frac u h\,dy\,dz\right|
\le C(L\epsilon)^{-1/2}\|u\|_{L^4}
\le C L^{-1/2}\sqrt{\gamma}
\left(\lambda^{-1}\int_S|\nabla\phi|^2\right)^{1/2}.
$$

$x=0$ 的零迹消去金属内常数。取 $L=1$ 并吸收平方项，得到最小序列的金属缩放能量、所有非负平方项和 $D_\ell$ 都一致有界。实际最优温度满足 $0\le V\le1$。

在金属的放大坐标中，局部度量趋于单位阵，缩放后 $L^6$ 范数有界，子列弱收敛到 $w$，紧子盘上的迹强收敛于 $L^2$。当 $\gamma_*=0$ 时极限为零。金属能量取弱下极限。对固定 $L>1$，在 $\rho<L\epsilon$ 的轴向能量保留两个面积分，因 $\epsilon^2/h\to2/(\alpha_*^2+r^2)$ 得内区相应项。在 $r=0$ 可能奇异时先避开原点，再对非负项单调取极限。$r>L$ 的负尾由上式一致控制。

对任意固定 $\rho_0>0$，在 $\rho>\rho_0$ 把 $D_\ell$ 的部分与 $u^2/h$ 合并，还原 $|\partial_x\phi|^2$。负的一次项趋零。在该外区，金属趋零、迹连续，弱下半连续性给出外能量。可用将 $x,y$ 各除以 $\ell$ 的映射固定外盒，映射趋于恒等。随后令 $\rho_0\downarrow0$，不对中间环带的非负能量作重复计数。唯一可能的外域孤立缺点为接触点，函数有界且点的三维 $H^1$ 容量为零。故极限具有所需零迹。最后令 $L\to\infty$，得到下界。

### 3.2. 恢复序列与上界

外区可先取有界且在接触点附近为零的 $\phi$。由截断及半径 $\sigma$ 的截断函数能量 $O(\sigma)$ 可逼近任一外区可行函数。将其越过 $x=1$ 零延拓，越过 $y=\pm1$ 作反射延拓，能量趋于外区原值。

内区先取紧支撑光滑 $w$，$\alpha_*=0$ 时要求原点附近等于 1。按放大坐标把它置于金属，在隙内取 $\phi=u(\ell-x)/h$，因此 $D_\ell=0$ 在该小邻域。对固定放大支撑半径，新增横向能量由

$$
C\int_{\rho<L\epsilon}\left(h|\nabla_{y,z}u|^2+
(1+u^2)\frac{\rho^2}{h}\right)\,dy\,dz=O_L(\epsilon^2)
$$

控制，内外试函数最终支撑分离。若 $\gamma_*=0$ 直接取 $w=0$。其余情况内区能量趋于所需两项。对一般 $w$，远处先作截断，使用 $L^6$ 控制截断梯度，迹的 $L^4$ 性质控制权重尾部。若 $\alpha_*=0$，近原点将 $w$ 切换为 1。尺度 $r_0$ 的转换层能量由 $C\|w-1\|_{L^6(B_{2r_0}^+)}^2$ 和局部梯度能量控制，均趋零，原点迹项的损失由其可积性控制。再在其余区域光滑化即得恢复序列。这一论证也直接给出 $\inf\mathcal J_{\alpha,\gamma}$ 在紧参数集 $\max(\alpha,\gamma)=1$ 上的连续性。

## 4. 半空间问题的精确求和

先取 $\alpha,\gamma>0$，再用连续性延拓。内区坐标重缩放为 $p/\alpha$ 和 $Y/\alpha$，令 $s=\gamma/\alpha$，并仍用 $\rho,Y$ 表示重缩放坐标。最优 $w$ 调和，平面外法向为 $-\partial_Y$，

$$
-\partial_Y w=\frac{2s}{1+\rho^2}(1-w),\qquad w\in\dot H^1(\mathbb H).
$$

这是一个独立的局部极限问题。对 $p\in\mathbb R^2$ 取球映射，$D=\rho^2+(Y+1)^2$，

$$
Z=\frac{(2p,\rho^2+Y^2-1)}{D},\qquad
\omega=2/D,\qquad w=\sqrt\omega\,U(Z).
$$

半空间映入单位球。平面上 $q=Z_3=1-\omega$。Kelvin 变换使 $U$ 调和，$-\partial_Y w=\omega^{3/2}(\Lambda+1/2)U$，其中球内导纳 $\Lambda P_j=j P_j$。右端变为 $s[(1-q)^{-1/2}-U]$。由 Legendre 生成函数

$$
(1-q)^{-1/2}=\sqrt2\sum_{j\ge0}P_j(q),\qquad
U|_{\partial B}=s\sqrt2\sum_{j\ge0}\frac{P_j(q)}{j+1/2+s}.
$$

第一式按 Abel 或 $H^{-1/2}$ 取，第二式在迹能量中收敛。对 $s$ 固定，利用正交性与 $dq=4\rho(1+\rho^2)^{-2}d\rho$，

$$
\begin{aligned}
\int_0^\infty w(\rho,0)\frac{\rho\,d\rho}{1+\rho^2}
&=\frac12\int_{-1}^1 U(q)(1-q)^{-1/2}\,dq\\
&=\sum_{j\ge0}\frac{s}{(j+1/2)(j+1/2+s)}
=\psi(1/2+s)-\psi(1/2).
\end{aligned}
$$

对驻值方程取 $w$ 为测试，消去能量二次项。因此

$$
\inf\mathcal J_{\alpha,\gamma}=2\pi\log(1+\alpha^{-2})
-4\pi[\psi(1/2+\gamma/\alpha)-\psi(1/2)] .
$$

$\alpha=0,\gamma=1$ 时极限为 $4\pi\psi(1/2)$，$\alpha=1,\gamma=0$ 时为 $2\pi\log2$。与 $J_{\eta,\epsilon}$ 相加，$\log(1+\alpha^2)$ 及重缩放项准确相消。由任意子列再取收敛子列，得到第 1 节的联合公式，且

$$
C(t)=\frac{c_b+E_b(t)}{4t}.
$$

左边的极限不含 $b$，说明右边的组合也不依赖分割位置。常数来自真实方胞，不能由半空间公式独自确定。

## 5. 极限次序和横向局部校验

- 固定 $\eta>0$，$\lambda\to0$ 时 $K$ 有限，随后 $\eta\to0$ 时 $K=(\pi/t)\log(1/\eta)+C(t)+o(1)$。
- $\eta/\lambda\to0$ 且 $\lambda\to0$ 时，$K=(\pi/t)[\log(1/\lambda)+\psi(1/2)]+C(t)+o(1)$。两个迭代极限作为扩展实数都发散，归一化的对数增长率依赖路径。固定有限 $\lambda$ 再令 $d\uparrow1$ 由单调性和 Voigt 界得到有限值。
- $\lambda=s\eta$ 时，$K(t,d,0)-K(t,d,\lambda)$ 乘上 $t/\pi$ 趋于 $\psi(1/2+s)-\psi(1/2)$。例如 $s=1/2,1$ 分别给 $2\log 2,2$。
- 在完美导体下，若 $t,\eta$ 一起趋零，同样的逐母线下界和 $P_\ell$ 上界还给出 $K=(\pi/t)\operatorname{arsinh}(t/\eta)+O(1)$。此处把窄隙改为固定 $|y|<b$ 的条带，$|z|<t<b$。$1/h=2/(\eta^2+y^2+z^2)+O(1)$，横向能量为 $O(t)$。将主项的 $y$ 积分延至实线只增 $O(t)$，再积 $z$ 即得。因此先取薄层会得到 $\pi/\eta$ 而非固定层高的对数。

## 6. 局部尺度和二维匹配

把接触尺度写作

$$
E(a,\lambda)=a\exp[\psi(1/2+\lambda/a)-\psi(1/2)],\quad
W(t,a,\lambda)=\frac{\pi}{t}\operatorname{arsinh}\frac{t}{E(a,\lambda)} .
$$

本章 $a$ 是窄隙参数 $\eta=\sqrt{1-d^2}/d$ 或其插值节点，绝非上下接触半径。$W$ 也只指局部标量。其在 $t=0$ 的值按极限 $\pi/E$ 计算。$E(a,0)=a$，$E(0,\lambda)=4e^{\gamma_E}\lambda$。本式保留固定 $t$ 的联合发散项，还保留理想导体下的共同薄层主项。它没有包括所有外区能量。

在薄层极限还能求出一个二维局部阻抗。令接触横坐标 $y=a\cot(\theta/2)$，用圆盘的 Dirichlet-to-Neumann 算子将导体半平面映到圆内。对单位厚度总流量 $Q$，局部通量 $2V/(a^2+y^2)$ 对角度的权为 $V/a$。远处的补偿点源在 $\theta=0$。因此局部问题满足

$$
(|\partial_\theta|+\lambda/a)V=\lambda Q\delta_0,\qquad
V/Q=\frac{a}{2\pi}+\frac{\lambda}{\pi}
\sum_{n\ge1}\frac{\cos(n\theta)}{n+\lambda/a}.
$$

在 $\theta\to0$ 时，减去 $\sum\cos(n\theta)/n=-\log(2|\sin(\theta/2)|)$，常数为 $\psi(1)-\psi(1+\lambda/a)$。圆盘另一端的镜像源与此点间距为 2，和单位圆盘 Neumann 对数核匹配后，取两侧电势差除以 $Q$，得到二维局部尺度

$$
R_2(a,\lambda)=\frac{a+2\lambda[-\log a+\psi(1)-\psi(1+\lambda/a)]}{\pi}.
$$

上式中圆盘 Fourier 级数与局部常数可直接核算。将它用于同时很薄、很密的三维单胞属于匹配近似，未证明该表达式在全部三参数极限下的一致剩余阶。

## 7. 六个参考截面

取 $a_i=0.02\,2^{i/2}$，$i=0,\ldots,5$。令 $K_i(t,\lambda)$ 为这些截面上的有限 Green 投影。每个面用[面内标量反射余项](lateral.md) $F$，以 $q=t/(0.4+0.6t)$ 加密小层高，反差取 $w=1-\sqrt{1-\beta}$。两个轴的 26 个节点为

$$
q_j=\sin^2\frac{j\pi}{51},\qquad w_j=\cos^2\frac{j\pi}{51},\qquad j=0,\ldots,25.
$$

投影基为 $T_n(2q-1),T_n(2w-1)$。对上述余弦 Radau 点，端点权 $b_0=1/2$，其余为 1，变换矩阵为 $(2-\mathbf1_{n=0}) b_jT_n(\xi_j)/\sum b_j$。两方向分别消去端点导数残差 $r$，方法为减去 $r(T_{25}-T_1)/(25^2-1)$。此项在两端的值都为零。制表的 $t=0$ 行用二维正方阵级数的高阶截断求值。每面按 $q$ 的阶次在外、$w$ 的阶次在内，依面序写入 `EDGE`。同一张表在 $w=1$ 同时给出完美导体值。这里只插值解析算子响应。

## 8. 逐项复现在线式

下面 $\mathscr L[z_i,y_i](z)$ 表示取六对数据的固定 Lagrange 多项式 $\sum_i y_i\prod_{j\ne i}(z-z_j)/(z_i-z_j)$。设 $W_i=W(t,a_i,\lambda)$，$C_i=K_i(t,0)-W(t,a_i,0)$，$S=1/W(t,a,\lambda)$，$S_i=1/W_i$。有限反差支路取

$$
K_f^{-1}=1+
\frac{\mathscr L[W_i,(1/K_i(t,\lambda)-1)(1+a_i^2)](W)}{1+a^2}.
$$

除去 $d^2$ 保留弱反差的一阶项。在程序里直接从 $F$ 计算 $1/K_i-1$，避免同材相消。

高反差支路以 $h=\sqrt{a^2+t^2/3}$ 为横向均方尺度。$t^2/3$ 是 $z^2$ 在截面上的平均值。记 $Z=E(h,\lambda)/\pi$。在全局倒数中提取

$$
R=S+\frac{2\lambda}{\pi}\log(Z/S)+R_2(h,\lambda)-Z .
$$

这使 $t=0$ 时 $R=R_2(a,\lambda)$，$\lambda=0$ 时 $R=S$。设 $R_i$ 是 $a_i$ 上的相同量，

$$
\begin{aligned}
C_*&=\mathscr L[\sqrt{a_i^2+\lambda^2},C_i](\sqrt{a^2+\lambda^2}),\\
r_*&=R+\mathscr L[\sqrt{S_i},1/(K_i-C_i)-R_i](\sqrt S).
\end{aligned}
$$

其中平方根使有限反差时关于 $a^2$ 的延拓保持偶性。$C_*$ 近似 $K-W$ 在理想导体下的剩余量，与第 1 节 $C(t)$ 相差 $-(\pi/t)\log(2t)$ 的常数基准。$K_i$ 在未注参数时均取 $K_i(t,\lambda)$。

### 8.1. 比表中最小间隙更小而且层高同阶

设 $s(x)=u^2(3-2u),\,u=\min(1,\max(0,x))$，这是两端斜率为零的三次拼接函数。当 $a<a_0$、$2a_1t<a$ 且 $\lambda<2a$ 时，保留 $t/a,\lambda/a$，对 $i=0,1$ 取 $b_i=a_i/a$。令 $C_i(t)$ 显式带出高度，

$$
D_i=\frac1{b_i}\left[\frac1{K_i(b_it,b_i\lambda)-C_i(b_it)}-
\frac1{K_i(0,b_i\lambda)-C_i(0)}\right].
$$

把 $D_0,D_1$ 按 $a_0,a_1$ 线性外推到 $a$，加到同一算法在 $t=0$ 给出的 $r_*(0,a,\lambda)$ 上，得 $r_{\rm sim}$。此步相减消去两种高度共同的二维远区对数项。将两种阻抗分别取倒数后拼接

$$
U=(1-\omega)/r_*+\omega/r_{\rm sim},\qquad
\omega=s(2-\lambda/a)s(2-4a_1t/a).
$$

其余情况 $U=1/r_*$。最后令

$$
K_h=C_*+U,\qquad
K_{\rm gap}=(1-\tau)K_h+\tau K_f,\quad \tau=s(2\lambda/a_0-1).
$$

当 $\tau=1$ 时只算 $K_f$。在六个参考间隙处两支路取相同的 $K_i$，相似支路在 $a=a_0$ 也有同一极限。

### 8.2. 常规区域与窄隙区域

令 $a_*=\sqrt{1-d_*^2}/d_*$，$d_*=0.997$。$a\ge a_4=0.08$ 用常规有限式，$a\le a_*$ 用 $K_{\rm gap}$，中间以 $s((a-a_*)/(a_4-a_*))$ 为常规式的权重。分支端点 $0.02$、比值 $\sqrt2$、坐标参数 0.4 及阶数是计算分辨率和插值选择。它们不属于原边值问题的物性常数。选择依据是自身高阶级数的收敛、坐标条件数及计算量，发生在夹具数据验证前。

### 8.3. 特殊函数的计算

对 $x\ge1/2$，取 $y=x+8$，程序使用

$$
\psi(x)-\psi(1/2)\simeq
\log y-\frac1{2y}-\sum_{r=1}^{8}\frac{B_{2r}}{2r\,y^{2r}}
-\sum_{j=0}^7\frac1{x+j}+\gamma_E+2\log2 .
$$

$B_{2r}$ 是 Bernoulli 数。平移来自 $\psi(x+1)-\psi(x)=1/x$。正实轴截断余量不超过 $|B_{18}|/(18y^{18})$，在此范围小于 $10^{-16}$，还需计浮点舍入。计算步数与输入无关，无特殊函数库依赖。常规式只需四则运算和平方根。

## 9. 极密高反差的稳定求值

为避免大数相消，程序同时求出 $v_0=F_i(1)$ 和 $\Delta v=F_i(w)-F_i(1)$。这里 $w=1-2\sqrt{r_\beta}$ 是投影自变量，$F_i$ 已在高度方向求值。令 $D_n=T_n(w)-1$，直接递推

$$
D_0=0,\quad D_1=-2\sqrt{r_\beta},\qquad
D_{n+1}=2wD_n-D_{n-1}+2D_1 .
$$

设 $f_i=\pi m/[4(1+a_i^2)]$。从标量分式通分可得

$$
\Delta K_i=\frac{2 f_i(\beta\Delta v-r_\beta)}
{[1-\beta(f_i+v_0+\Delta v)](1-f_i-v_0)},\qquad
\frac1{K_i-C_i}=\frac{S_{i0}}{1+S_{i0}\Delta K_i},\qquad S_{i0}=\frac1{W(t,a_i,0)} .
$$

于是需插值的阻抗余量可以改写成

$$
\frac1{K_i-C_i}-R_i=
-\frac{\Delta K_i S_{i0}^2}{1+\Delta K_i S_{i0}}
-(S_i-S_{i0})-(R_i-S_i).
$$

令 $q=\psi(1/2+\lambda/a_i)-\psi(1/2)$，$e=\exp q$，$u=t/a_i$，$v=u/e$。由双曲正弦差角恒等式，

$$
b=\frac{\exp(2q)-1}{e\sqrt{1+v^2}+\sqrt{1+u^2}},\qquad
S_i-S_{i0}=\frac{\pi S_i S_{i0} b}{a_i e}\frac{\operatorname{arsinh}(vb)}{vb}.
$$

这就是 `resistance_shift` 的计算式，用 `exp_m1` 评价指数差。$t=0$ 时直接代入二维局部阻抗 $R_2$，`disk_shift` 只计算 $R_2-a/\pi$。衔接权重为 0 或 1 时跳过另一支。$\operatorname{arsinh}(x)/x$ 在 $|x|<10^{-8}$ 取 1，所略首项为 $-x^2/6$。$r<2^{-16}$ 时为避免半整数点相消，使用

$$
\psi(1/2+r)-\psi(1/2)
=\frac{\pi^2}{2}r-7\zeta(3)r^2+\frac{\pi^4}{6}r^3+O(r^4),
$$

它来自 $\sum_{n\ge0}r/[(n+1/2)(n+1/2+r)]$ 的展开。以上是同一有限公式的数值实现细节。

## 10. 可信范围

渐近式、正交展开及变分界各有独立依据。**六截面拼接是数值验证过的有限近似。** 它以端点条件限定形状，没有从原偏微分方程推出高反差与二维项的唯一组合方式。$a<0.02$ 涉及外推。在独立加密数据中，最小 $a=0.0075$，且这个区间的加密点仅覆盖 $0\le t\le0.27$。另有联合极限试验延伸到 $a=0.004$。比这些范围更极端时应优先用高阶计算复核。全域能量界的离散抽测不构成连续误差证书。
