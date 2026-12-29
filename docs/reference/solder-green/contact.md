# G4 的接触内解与对数分离

[Green 方法](../solder-green.md) · [厚向 G4](axial.md) · [谱隙与薄层](spectrum.md) · [圆盘扩散热阻](disk.md)

本页 $K=k_z/k_b$，$G_*$ 是厚向孤立贯通项。先确定高反差与小接触圆共同控制的两个尺度，再导出快速表达式中被减去又加回的局部函数。

## 1. 接触线的幂律

令 $\theta=\arccos t$。在接触线的法截面内，基体楔角为 $\theta$，焊料楔角为 $\pi-\theta$。减去端面温度后，距接触线 $\rho$ 很小时，冻结边界切线所得二维局部模型在两侧分别取 $\rho^\sigma\sin(\sigma\phi)$ 与 $\rho^\sigma\sin[\sigma(\pi-\phi)]$，角度从基体侧端面起算。由两项传输条件得到

$$
\cot(\sigma\theta)+\kappa\cot(\sigma(\pi-\theta))=0,\qquad
\sin(\pi\sigma)=\beta\sin((\pi-2\theta)\sigma).
$$

第二式在第一支非零解上等价。$\kappa=1$ 时 $\sigma=1$，$\kappa\to\infty$ 时 $\sigma=\pi/[2(\pi-\theta)]$。对 $\kappa>1$ 首根在两者之间，有限反差也可能有可积的 $\rho^{\sigma-1}$ 热流奇性。局部根给出允许的首项，并不保证每种载荷该项系数都非零。单独用平滑整球谐波逼近端部会减慢收敛。若对平直无限楔用 $\rho^{i\xi}$ 作 Mellin 变换，两侧的导纳分别正比于 $\xi\coth[(\pi-\theta)\xi]$、$\xi\coth(\theta\xi)$。二者差比和值为

$$
\frac{\sinh[(\pi-2\theta)\xi]}{\sinh(\pi\xi)}
\ \longrightarrow\ q_e=1-2\theta/\pi=\frac2\pi\arcsin t .
$$

$q_e$ 为局部边缘的谱尺度。[谱隙推导](spectrum.md)给出了三维全局算子的独立夹逼。

## 2. 高反差与小接触圆的联合首项

以下给出一个直接的能量夹逼。固定 $0<d<1$，$c,\lambda\downarrow0$，无须规定二者的相对速度。令 $U=T/t$ 在上半胞从 0 到 1，$E=E_s+\lambda E_b$ 为其最小能量，$E_j=\int_{\Omega_j^+}|\nabla U|^2$。则 $K/(\kappa f_0)=t E/\pi$。有

$$
\boxed{\frac{K}{\kappa f_0}=\frac{4c}{\pi}
   +4\lambda\log\frac1{c+\lambda}+o(c)+O_d(\lambda).}
$$

这是联合首阶式。对数中把 $c+\lambda$ 换成 $\max(c,\lambda)$ 只影响 $O(\lambda)$，不能据此指定对数中的常数或过渡函数。

### 2.1. 焊料的极限容量

在上端使用朝内坐标 $y=t-z$，球面距端面
$$
h_c(r)=t-\sqrt{1-r^2}=\frac{r^2-c^2}{t+\sqrt{1-r^2}},\qquad r>c .
$$
焊料单独最小能量 $E_s^*=\pi G_*/t$。半空间绝热面上的等温圆盘（半径 $b$）解可写为
$$
U_b(r,y)=\frac2\pi\arcsin\frac{2b}
{\sqrt{(r+b)^2+y^2}+\sqrt{(r-b)^2+y^2}} .
$$
它在盘上为 1，盘外法向导数为零，盘向内的正热流为 $2/(\pi\sqrt{b^2-r^2})$，面积积分给出能量 $4b$。截断在固定小半球内，因远处 $U_b=O(b/\text{距离})$，平滑截断只增加 $O(b^2)$。取 $b=c$ 并限制到焊料内得 $E_s^*\le4c+O(c^2)$。

下界取最小解并将坐标按 $c$ 放大。在任意固定半球内，焊料下边界在新坐标下是 $[h_c(c\rho)]_+/c$（在盘内取 0），一致趋于 0，斜率在该半球是 $O(c)$。拉平后局部 $H^1$ 有界。原域是单位半球只在靠上端切去小帽，具有一致的局部 Lipschitz 图覆盖与中面零迹 Poincaré 常数。因此 $\|U\|_6^2\le C E_s$，放大后的 $L^6$ 范数也一致有界。对角抽取局部弱极限得到半空间有限能量、$L^6$、单位盘迹为 1 的可行场，常数场不满足此远场条件。弱下半连续性给 $\liminf E_s^*/c\ge4$。所以 $G_*=4tc/\pi+o(c)$。更高阶的 $\log c$ 匹配参见项目的[绝热形状因子推导](../solder-compact.md)。[圆盘能量证明](disk.md)给出含有限部的结果。

### 2.2. 加入基体后的下界

固定小 $r_0>0$，记 $b=c+\lambda$。在 $2b<r<r_0$ 环带沿竖直线用 Cauchy–Schwarz，
$$
E_b\ge\int\frac{(1-U_s)^2}{h_c(r)}\,r\,dr\,d\varphi
\ge4\pi\log(1/b)-C-C\int_{2b}^{r_0}\int_0^{2\pi}|U_s|\,\frac{dr}{r}\,d\varphi .
$$
$U_s$ 是球面温度。第一项的系数由 $1/h_c=2/r^2+O(1+c^2/r^4)$ 得到。使用一致的 $H^1\to L^4$ 三维边界迹不等式与中面零值条件，$\|U_s\|_{L^4(dS)}\le C E_s^{1/2}$。上式最后一个积分由 Hölder 控制为 $C E_s^{1/2}/\sqrt b$，因为 $dS\asymp r\,dr\,d\varphi$ 且 $\|r^{-2}\|_{4/3}=O(b^{-1/2})$。写 $E_s=E_s^*+v^2$。利用 $\sqrt{E_s^*}=O(\sqrt c)$ 及 $v^2-C\lambda v/\sqrt b\ge-C'\lambda^2/b$，得到
$$
E\ge E_s^*+4\pi\lambda\log(1/b)-O(\lambda).
$$

### 2.3. 联合上界

焊料中用半径 $b$ 的上述截断圆盘解，从而实际小盘保持温度 1，焊料能量至多 $4b+O(b^2)$。在 $c<r<r_0$ 的基体狭缝中用 $1-y[1-U_b(r,h_c)]/h_c$，在远处用固定宽度的光滑延拓衔接中面、球面和端面，代价 $O_d(1)$。截断可选得在 $r<r_0,\ y=h_c$ 恒为 1，过渡区离盘固定距离，延拓常数不依赖 $b$。

记 $F(r)=1-U_b(r,h_c)$。垂直梯度能量为 $2\pi\int F^2 r\,dr/h_c$。$r>2b$ 部分用 $0\le F\le1$ 给出 $4\pi\log(1/b)+O(1)$。$c<r<2b$ 由圆盘式有 $F^2\le C[(r-b)_++h_c]/b$，又 $r h_c^{-1}\le 2/(r-c)$，故该段为 $O(1)$。径向梯度部分至多常数乘
$$
\int_c^{r_0}\left(h_c |F'|^2+\frac{|h_c'|^2 F^2}{h_c}\right)r\,dr .
$$
第二项因 $h_c'=O(r)$ 有界。第一项在 $r<2b$ 用 $|\nabla U_b|^2\le C/(b\sqrt{(r-b)^2+h_c^2})$，在 $r>2b$ 用 $|\nabla U_b|\le C b/r^2$，均由显式式直接求导得到，积分亦有界。因此 $E\le4c+4\pi\lambda\log(1/b)+O_d(\lambda+c^2)$。和下界合并即得框中公式。$c=0$ 单独取 $b=\lambda,E_s^*=0$，同一论证依然成立。

### 2.4. 交换极限需要说明观察的量

* 固定 $c>0$，$K$ 随 $\kappa$ 线性增大，斜率为 $f_0 G_*$。先取 $c\downarrow0$，则 $K(1,d,\kappa)=4 f_0\log\kappa+O_d(1)$。
* 裸值 $K$ 的两个迭代极限在扩展实数中都是 $+\infty$，$K/\kappa$ 则都到 0。所谓不可交换体现在**首项标度与非一致性**。例如对 $K/\log\kappa$，先缩盘得 $4 f_0$，先增大反差得 $+\infty$。
* $c=\alpha\log\kappa/\kappa$ 时 $K/(4 f_0\log\kappa)\to1+\alpha/\pi$。两个贡献相当的尺度是 $\kappa c\asymp\log\kappa$。狭缝内局部 Robin 条件开始变化的尺度则是 $\kappa c=O(1)$，两者需区别。

## 3. 环面坐标给出的接触区过渡函数

第 2 节用能量夹逼确定联合首项。局部模型用于构造有利于投影的过渡坐标。减去再加回同一函数的操作在未投影时是恒等式，选取这个坐标并不要求完整温度场逐点满足内解。

### 3.1. 由薄隙到常系数 Robin 问题

以 $c$ 为内尺度，记 $\rho=r/c,\ Y=(t-z)/c,\ s=\lambda/c$。温差按热端至中面归一，$v=1-U_s$ 是焊料温度相对热端的亏量。令 $c\to0$ 而 $s$ 有界。在固定 $\rho>1$ 上 $h_c\simeq c^2(\rho^2-1)/2$，跨缝首阶温度近似线性，得到局部问题

$$
\Delta v=0\quad (Y>0),\quad v\to1\quad (\rho^2+Y^2\to\infty),\qquad
v|_{\rho<1,Y=0}=0,\qquad
\partial_Y v|_{\rho>1,Y=0}=\frac{2s}{\rho^2-1}v .
$$

它来自接触圆邻域的主平衡。这里使用局部轴对称，不改变外部的正方形边界。令 $C=\cosh\xi$，

$$
\rho=\frac{\sinh\xi}{C-\cos\eta},\quad
Y=\frac{\sin\eta}{C-\cos\eta},\quad 0<\eta<\pi,\quad \xi>0 .
$$

盘内是 $\eta=\pi$，盘外是 $\eta=0$。在盘外 $\rho^2-1=2/(C-1)$，$\partial_\eta=(C-1)^{-1}\partial_Y$，所以恰好是 $\partial_\eta v=s v$。这一步消掉了变化很快的系数。

### 3.2. Mehler–Fock 表达

记 $P_k(C)=P_{-1/2+ik}(C)$，$T_k=\tanh(\pi k)$。将 $v=\sqrt{2(C-\cos\eta)}\,V$ 代回轴对称 Laplace 方程，可得
$$
 V_{\xi\xi}+\coth\xi\,V_\xi+V_{\eta\eta}+\tfrac14V=0 .
$$
分离变量给出 $P_k$ 和 $\sinh[k(\pi-\eta)]$。在有限能量局部解的变换意义下取
$$
 v=\sqrt{2(C-\cos\eta)}
 \int_0^\infty P_k(C)
 \frac{k T_k\sinh[k(\pi-\eta)]}{k\cosh(\pi k)+s\sinh(\pi k)}\,dk .
$$

核的归一化有两种检查。常数 1 除以根号因子后的展开系数为 $f_0(k,\eta)=\cosh[k(\pi-\eta)]/\cosh(\pi k)$，这里 $f_0(k,\eta)$ 只在本小节表示核。代入
$$
P_k(\cosh\xi)=\frac{\sqrt2}{\pi}\int_0^\xi
\frac{\cos(kx)}{\sqrt{\cosh\xi-\cosh x}}dx
$$
并用双曲正割的 Fourier 变换，内积分变成 $\sin(\eta/2)\cosh(x/2)/(\cosh x-\cos\eta)$，令 $v'=\sinh(x/2)$ 即得 $1/\sqrt{2(C-\cos\eta)}$。其次，在 $\eta=0$，所给系数 $f_s$ 满足 $(\partial_\eta-s)f_s=-k\tanh(\pi k)$。由 Mehler–Fock 反演，右端在 $C$ 空间仅支撑于 $C=1$，即无穷远点，其他位置的 Robin 条件成立。$k$ 大时 $f_s$ 与 $f_0$ 的共同主部为 $e^{-k\eta}$，保证归一的远场。端面上的变换在需要时取 Abel 极限。$s=0$ 还原圆盘问题。

### 3.3. 有限部和适于快速计算的坐标

轴上 $\xi=0,\ P_k(1)=1,\ Y=\cot(\eta/2)$。有 $1-v=2\sin(\eta/2)\int(f_0-f_s)dk$。减去大 $k$ 项 $s e^{-k\eta}/(k+s)$ 并令 $\eta\downarrow0$，余下的收敛积分为
$$
I(s)=\int_0^\infty k\left(\frac1{k+s}-\frac{T_k^2}{k+s T_k}\right)dk .
$$
被减项的积分为 $s e^{s\eta} E_1(s\eta)$，小参数时为 $-s(\gamma_E+\log(s\eta))+o(1)$。故
$$
 Y(1-v)(0,Y)=2I(s)+2s[\log(Y/(2s))-\gamma_E]+o(1).
$$
这里 $\gamma_E$ 为 Euler 常数。$I(0)=\int\operatorname{sech}^2(\pi k)dk=1/\pi$。当 $s\to\infty$ 时 $s I(s)\to\int k(1-T_k)dk=1/24$，可由 $1-\tanh(\pi k)=2/(e^{2\pi k}+1)$ 求和得到。

取 $j=\partial_Y v|_{Y=0}$。半空间 Neumann Green 核给 $Y(1-v)(0,Y)=\int_0^\infty j(\rho)\rho/\sqrt{1+\rho^2/Y^2}\,d\rho$。因 $j\sim 2s/\rho^2$，扣除尾项 $2s/\rho$（从 $\rho=1$ 起）后，尾项本身对该式贡献 $2s\log(2Y)+o(1)$。从而局部模型在 $\rho<L$ 的总无量纲通量除以 $\pi$，再换回球半径尺度，是
$$
4c I(s)+4\lambda[\log(L/(4s))-\gamma_E]+o(c)\qquad (s\ {\rm fixed},\ L\to\infty).
$$
外区截断半径是 $cL$。若外解的对数有限部与此重叠区常规匹配，则减去焊料主项 $4c/\pi$ 后，除以 $4\lambda$ 的奇异部分为
$$
\begin{aligned}
\mathcal H(c,\lambda)&=-\log\lambda+\frac{I(\lambda/c)-1/\pi}{\lambda/c}
=-\log(\lambda+c/\pi)+J\left(\frac{c}{c+\pi\lambda}\right),\\
J(u)&=\int_0^\infty
\left(\frac{T_k^3}{k+sT_k}-\frac1{k+s+1/\pi}\right)dk,\quad
s=\frac{1-u}{\pi u}.
\end{aligned}
$$
选 $1/\pi$ 来自 $k/\tanh(\pi k)$ 在原点的极限，且消去大 $s$ 时的 $1/s$ 项。$J(0)=0,\ J(1)\simeq-0.03377665746$，只需很短的单变量多项式。实现对 $k>8$ 用 $T_k=1$ 后的解析积分，舍去的差按 $e^{-16\pi}$ 衰减。$\mathcal H$ 在 $\lambda=0,c>0$ 时用右式取极限，$c=0,\lambda>0$ 时为 $-\log\lambda$。

局部模型本身没有给出方阵外区的有限常数。实际用单列 Green 矩减去 $2\mathcal H$，再展开余量。因 $1-\beta\sim2\lambda$，因子 2 正是上面 $4\lambda$ 的换算。

## 4. 从内解到实际变量

把积分中的 $s=(1-u)/(\pi u)$ 代回，取 $T_k=1$ 处理 $k>8$ 的指数尾，得

$$
J(u)\simeq
\int_0^8\frac{T_k^3 u}{ku+(1-u)T_k/\pi}\,dk
-\log[1+(8\pi-1)u].
$$

第二项来自将被减的分式与尾项一起积分。由 $I(s)=1/(24s)+o(s^{-1})$ 与
$J=(I(s)-1/\pi)/s+\log(1+1/(\pi s))$ 得 $J(u)/u^2\to\pi^2/24-1/2$。`LOCAL` 展开这个有界函数。用于极小端圆插值的 $b=\pi G/4$、$u=b/(b+\pi\lambda)$ 给出

$$
4bI(\lambda/b)
=G u\left[\frac{u+(1-u)\log(1-u)}{u^2}+(1-u)\frac{J(u)}{u^2}\right].
$$

这一步只需将 $I$ 与 $J$ 的关系解回。$\lambda=0$ 时其值为 $G$，固定正 $\lambda$ 且 $c\to0$ 时首项为 $c^2/(6\lambda)$。外部方阵的常数仍由完整反射矩决定。极小端圆采用这一坐标作两点插值的误差没有全参数域证书。
