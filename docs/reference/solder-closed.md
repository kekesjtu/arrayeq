# 截球的无矩阵闭式近似

[精度和耗时](solder-reduction.md) · [共用形状因子和五阶方法](solder-compact.md) · [系数推导](solder-moments.md) · [Rust 实现](../../src/solder/closed.rs)

给定节距的满方阵 C4、BGA 可用 `"method": "closed"` 显式选择本方法，复现原默认结果。省略 `method` 或指定 `auto` 时采用 [`green`](solder-green.md)。`closed` 运行时只有标量运算、初等函数和固定长度的有限和。无需积分点、线性方程求解或迭代收敛判据。这里的“闭式”指**近似公式可直接求值**。本文没有推导出三维截球问题的精确闭式解。

各系数由几何、极限展开和晶格和确定。没有用 FEM 反求常数。为连接两个极限，仍需选取插值函数、近邻范围和幂级数截断。开发中比较过这些选择在已有 520 组数据上的误差。固定结构后，另外计算了 30 组 `check`，见[夹具](../../tests/fixtures/README.md)。

## 1　主公式

记 $D$ 为最大横径，$p$ 为节距，$H$ 为层高。$k_s$ 和 $k_b$ 是焊料及基体热导率，$k_s\ge k_b>0$。同材时直接返回共同导热率。下文取

$$
d=D/p,\quad t=H/D,\quad c=\sqrt{1-t^2},\quad
m=1-t^2/3,\quad f_0=\pi d^2/4,\quad f=f_0m ,
$$

$$
\lambda=k_b/k_s,\qquad \delta=k_s/k_b-1,\qquad
\beta=\frac{1-\lambda}{1+\lambda}.
$$

与[显式单胞](../arrayeq使用说明/fem.md)使用相同的边界条件，加载方向两端各自等温，其余各面绝热。焊料体积分数为 $f$。令 $H_0$、$H_{\rm n}$ 分别为单列及其邻列对厚向弱反差矩的贡献，$\widehat G$ 为[绝热侧壁形状因子](solder-compact.md)。厚向解写成贯通焊料通道和基体参与的余量

$$
r=m-\widehat G,\qquad
\boxed{k_z=k_b+(k_s-k_b)f_0\left[\widehat G+
\frac{rY}{Y+\delta}\right].}
$$

面内解写成偶极贡献和高阶反射的乘积

$$
P=\frac{\beta(H_0+H_{\rm n})}{m}+\beta^2 D_\perp,\qquad
\gamma=\sqrt{\frac{m}{2-m}},\qquad \beta_{\rm cyl}=\frac{1-\lambda\gamma}{1+\lambda\gamma},
$$

$$
\boxed{\frac{k_x}{k_b}=\frac{k_y}{k_b}
=1+\frac{2\beta f}{1-\beta f-P}
\left[1+\left(\frac{\beta}{\beta_{\rm cyl}}\right)^2
\left(\frac{S(\beta_{\rm cyl})}{S_0(\beta_{\rm cyl})}-1\right)\right].}
$$

这里 $S/S_0$ 是方阵圆片的多极增量与仅保留偶极时的增量之比。下文给出 $Y,D_\perp,S,S_0$ 的计算式。代码将含 $\delta$ 的分子分母同时乘 $\lambda$ 以减小大反差时的动态范围。

## 2　两方向共享的弱反差矩

小反差下，$k_e/k_b=1+\delta f-\delta^2 M_e+O(\delta^3)$。对镜面延拓的周期单胞，取焊料指示函数 $\chi$。一阶温度扰动的 Fourier 解含方向因子 $q_e^2/|\mathbf q|^2$。对非零波矢求和，再用 Parseval 等式，有

$$
M_e=\sum_{\mathbf q\ne0}|\widehat\chi(\mathbf q)|^2
\frac{q_e^2}{|\mathbf q|^2},\qquad
2M_x+M_z=f(1-f).
$$

由此，近似 $M_z=f_0(H_0+H_{\rm n})$ 的同时也就得到了 $M_x$。两个方向的二阶项共享同一份几何信息。特别地，面内分母中 $\beta(H_0+H_{\rm n})/m$ 的符号和系数由这一关系决定。

令 $\zeta$ 为 Riemann zeta 函数。按[薄层展开与相切球链极限](solder-moments.md)取

$$
a=\frac{2\zeta(3)}{\pi^3},\qquad
a_2=-\frac32a+\frac{145\zeta(5)}{4\pi^5},\qquad a_{\rm end}=\frac{2-\zeta(3)}9,
$$

$$
H_0=t^3\left[a+a_2 t^2+(a_{\rm end}-a-a_2)t^4\right].
$$

邻列保留第一个高度 Fourier 模式，以及距离为 $p,\sqrt{2}p,2p,\sqrt{5}p$ 的四圈点。记 $\mathcal H(t;y_0,s_0,y_1,s_1)$ 为在 0 和 1 匹配两端值及导数的三次 Hermite 多项式

$$
\mathcal H=y_0+s_0 t+[3(y_1-y_0)-2s_0-s_1]t^2+
[s_1+s_0-2(y_1-y_0)]t^3.
$$

定义

$$
R_1=\frac{\sqrt{2}\,\pi^3}{3}e^{-\pi},\qquad
R=\mathcal H\left(t;1,\frac{25/8-\pi^2/2}{\pi},R_1,(\pi-7/2)R_1\right).
$$

对每个无量纲距离 $l$，令 $q=d/l$、$w=tq/\pi$，取

$$
J(l)=\sqrt q\,e^{-2\pi(1/q-1)/t}
\left(1-\frac{w}{16}+\frac{9w^2}{512}\right),
$$
$$
H_{\rm n}=\frac{4t^{7/2}R^2}{\pi^4}
\left[J(1)+J(\sqrt2)+J(2)+2J(\sqrt5)\right].
$$

指数衰减来自高度波数 $\pi/t$，括号内三项来自 [NIST DLMF §10.40 的 $K_0$ 大参数展开](https://dlmf.nist.gov/10.40)。每圈的点数分别为 4、4、4、8。

## 3　厚向的有限反差项

采用两相导热的 Stieltjes 表示来组织极限和矩。关于变分界、谱表示和 Padé 近似的联系，参见 [Golden 和 Milton 的综述](https://www.math.utah.edu/~golden/docs/publications/Golden_Milton_ITCC_1983.pdf)。以下标量近似专用于本项目的截球几何。

分离 $\widehat G$ 后，余量的归一响应在 $\delta=0$ 时为 1。取 $x=H_0/r$，并用 $V_0,V_1$ 表示薄层和球链的方差系数。两端的矩及闭式常数 $B,C$ 按[系数推导](solder-moments.md)得到。令

$$
V=\frac{V_0t^2}{1-(1-V_0/V_1)t^2},\qquad A=\frac{rV}{4x^2},
$$

$$
Y=\frac{1}{x+H_{\rm n}/(rD_{\rm n})}+
\frac4r\ln\left(1+\frac{A\delta}{1+b\delta}\right),
$$
$$
b=\frac{c}{1+c}+\frac{B t^2}{1+C\delta},\qquad
D_{\rm n}=1+(1-c)\frac{\delta x}{1+\delta x}.
$$

选择这些函数时用到了以下约束和近似。

- 在 $\delta=0$，$Y=r/(H_0+H_{\rm n})$，代回主公式可恢复第 2 节的二阶矩。去掉邻列时，$Y$ 的一次项是 $V/x^2$。
- 对固定 $c>0$ 令反差增大，$Y$ 有界，$k_z/k_s\to f_0\widehat G$。当接触圆同时趋小时，球面与端面之间的狭缝厚度近似 $(\rho^2-c^2)/2$。在 $c\ll\rho\ll1$ 的环带积分，按 $f_0$ 归一后的基体贡献含 $4\ln(1/c)$，给出对数项的尺度。
- $c/(1+c)$ 连接薄层的 $1/2$ 和小圆端的线性截断。$D_{\rm n}$ 让邻列影响随非接触部分和材料反差变化。两者属于**插值假设**。不能由上述极限唯一确定整个中间区间，也不能据此给出严格误差界。

运行时 $r$ 小到浮点精度不可分辨时采用 $m$，以免出现 $0/0$。

## 4　面内的单列和方阵

### 4.1　单列和三维扩散

用[相切球链的多极矩](solder-moments.md)给出 $Q,Q',A_\perp,A'_\perp$，写成

$$
D_1=\frac{Q}{1+A_\perp\beta},\qquad
D'_1=\frac{Q'-A'_\perp\beta D_1}{1+A_\perp\beta},\qquad
D_\perp=t^3\mathcal H\left(t;a,-\frac{5+\beta}{90},D_1,D'_1-3D_1\right).
$$

取 $\gamma$ 时，按截球侧面面积平均，$\langle n_z^2\rangle=t^2/3$，$\langle n_y^2\rangle=m/2$。均匀半空间中，给定横向波数 $(q_y,q_z)$ 的调和模式按 $e^{-x\sqrt{q_y^2+q_z^2}}$ 衰减。由二维改为三维时，相应热阻的比值为 $|q_y|/\sqrt{q_y^2+q_z^2}$。

用界面法向的均方投影估计波数比，得到 $\gamma=\sqrt{m/(2-m)}$。在高阶反射中用 $\lambda\gamma$ 代替 $\lambda$，并保留首个往返反射的原始反差因子 $\beta^2$。这是从局部半空间到整体方阵的近似。间隙很窄时局部温度模式会集中，均方投影的代表性下降。

### 4.2　方阵圆片的有限和

以下简记 $b_*=\beta_{\rm cyl}$，$z$ 为以母球半径归一的高度，$v=d^2(1-z^2)$。使用方阵的圆柱多极展开，见 [Godin 第 V.A 节和式 (74)](https://arxiv.org/pdf/1201.1419#page=12)。归一化后将单片超出基体的部分写成

$$
\Delta(v)=\frac{2a_{\rm cyl} v}{1-a_{\rm cyl} v-\sum_{j\ge1}w_jv^{4j}},
\qquad a_{\rm cyl}=\frac\pi4 b_* .
$$

$w_j$ 收集从偶极出发、首次回到偶极的所有反射。对于奇阶 $n,l$，只有 $n+l$ 为四的倍数时保留跃迁。每一步的因子为

$$
b_*\binom{n+l-1}{n}S_{n+l}2^{-(n+l)} v^{(n+l)/2}.
$$

$S_{4j}$ 是正方晶格和。对于单位周期，取半周期 $\omega_1=1/2$，由 [DLMF 式 (23.5.4)](https://dlmf.nist.gov/23.5#E4) 得 $S_4=g_2/60=\Gamma(1/4)^8/(960\pi^2)\simeq3.1512120021538976$。取 $C_1=3S_4$，由 [Weierstrass 微分方程](https://dlmf.nist.gov/23.3) 和 [Laurent 展开](https://dlmf.nist.gov/23.9) 可递推

$$
C_j=\frac{6\sum_{i=1}^{j-1}C_i C_{j-i}}{(4j-2)(4j-3)-12},
\quad S_{4j}=C_j/(4j-1),\quad j\ge2 .
$$

各路径按 $v$ 和 $b_*$ 的幂次合并，系数在[编译期](../../src/solder/closed/square.rs)生成。举例说，$1\to3\to1$ 给出 $w_1=3S_4^2 b_*^2/256$。运行时只用一维标量递推

$$
c_0=1,\qquad c_n=a_{\rm cyl}c_{n-1}+\sum_{j=1}^{\lfloor n/4\rfloor}w_jc_{n-4j}.
$$

圆片高度矩可以逐次分部积分得到

$$
I_0=1,\quad I_n=\frac{(1-t^2)^n+2n I_{n-1}}{2n+1},\qquad
I_n=\frac1t\int_0^t(1-z^2)^n\,dz .
$$

因此高度平均在代数上已经完成。取 $S=\sum_{n=0}^{63} c_n d^{2n}I_{n+1}+S_{\rm tail}$。仅保留偶极时 $q=a_{\rm cyl}d^2$，$u=t\sqrt{q/(1-q)}$，得到

$$
S_0=\frac1q\left(\frac{\arctan u}{u(1-q)}-1\right).
$$

当 $q\to0$，取 $S_0\to m$。实现对反正切的小量余项使用泰勒式。

### 4.3　密排尾项

相邻高导圆柱间极窄的基体通道会使面内导热率具有反平方根奇性，参见 [Keller 1963](https://doi.org/10.1063/1.1729580)。沿截球高度积分后，局部形式为 $\int dz/\sqrt{1-d^2+d^2 z^2}$，对应对数增长。由此选择每四项分组后按 $q^j/j$ 衰减的尾项。这个近似在有限反差和任意截断阶数下没有精确性保证。

令 $g_{15},g_{16}$ 是有限和最后两个四项组的和，取 $q=\min(d^8,16g_{16}/(15g_{15}))$。$q$ 由本次解析级数直接给出。取

$$
S_{\rm tail}=16g_{16}
\frac{-\ln(1-q)-\sum_{j=1}^{16}q^j/j}{q^{16}} .
$$

若末组为零，则尾项取零。$q\le1/2$ 时直接取等价级数的前 32 项，避免两个接近的数相减。有限项数与小量分支属于数值实现选择。

## 5　应怎样理解这个结果

- $k_s=k_b$ 时返回同一材料热导率。小反差时两方向均满足 $k_e=k_b+f(k_s-k_b)+O((k_s-k_b)^2)$。
- 当 $t\to0$ 时，$\gamma\to1$，面内回到方阵圆柱的截断展开，厚向回到面积并联。
- 有限级数、端点延拓、波数近似和邻列截断都会影响结果。尤其在 $d$ 接近 1 时，建议同时对照 [`compact`](solder-compact.md) 或显式单胞。这里的无拟合只说明未用 FEM 标定数值参数，不意味着精确解或严格上界。
