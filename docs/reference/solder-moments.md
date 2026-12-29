# 截球闭式近似的系数推导

[主公式](solder-closed.md) · [绝热形状因子](solder-compact.md) · [球链求和源码](../../src/solder/closed/moments.rs) · [方阵级数源码](../../src/solder/closed/square.rs)

本节给出各无量纲系数的来源。薄层部分是形式渐近展开，球链接触端使用多极矩和一次投影。把这些端点信息延拓到整个截球范围时用到了[主公式](solder-closed.md)列出的插值假设。所有求和均独立于 FEM 数据。

下文取 $D/2$ 为单位，$t=H/D$，$d=D/p$，$f_0=\pi d^2/4$，$m=1-t^2/3$，$\delta=k_s/k_b-1$，$\beta=\delta/(2+\delta)$。$a=2\zeta(3)/\pi^3$。

## 1　厚向弱反差矩

令 $u=z/t\in[0,1]$，圆片半径 $R(u)=\sqrt{1-t^2u^2}$。单位球面上厚向扰动的源是法向分量 $n_z=z$，面积元为 $d\theta\,dz$。先只保留沿 $z$ 方向镜像重复的一列焊点。两端的温度扰动为零，按 $\sin(n\pi u)$ 展开。在横截面上解修正 Helmholtz 方程，轴对称格林核由修正 Bessel 函数组成。

记 $q=n\pi,\ \nu=q/t,\ F_n(u)=u\sin(qu)$。令 $R_<,R_>$ 分别为 $R(u),R(v)$ 中的较小值和较大值。单列贡献除以 $f_0$ 后为

$$
H_0=4t^2\sum_{n=1}^\infty\int_0^1\int_0^1
F_n(u)F_n(v)\, I_0(\nu R_<)K_0(\nu R_>)\,du\,dv .
$$

### 1.1　薄层端

使用 [DLMF §10.40](https://dlmf.nist.gov/10.40) 的大参数展开。提出 $t/(2q)$ 后，核至二次项为

$$
1-\frac{qt}{2}|u^2-v^2|
+t^2\left[\frac{u^2+v^2}{4}+\frac{1}{8q^2}
+\frac{q^2(u^2-v^2)^2}{8}\right].
$$

一次项对所有正弦模式求和后只取对角线 $u=v$，贡献为零。利用

$$
\int_0^1 u\sin(qu)\,du=\frac{(-1)^{n+1}}q,\qquad
\frac{\int_0^1 u^3\sin(qu)\,du}{\int_0^1 u\sin(qu)\,du}=1-\frac6{q^2},
$$
$$
\frac{\int_0^1 u^5\sin(qu)\,du}{\int_0^1 u\sin(qu)\,du}=
1-\frac{20}{q^2}+\frac{120}{q^4},
$$

得二次项相对于常数项的系数 $-3/2+145/(8q^2)$。求和后

$$
H_0 \sim a t^3+a_2 t^5+\cdots,\qquad
a_2=-\frac32a+\frac{145\zeta(5)}{4\pi^5}.
$$

这里按固定阶数展开核，再按正弦完备性取矩。没有据此假定高阶余项在整个 $t$ 区间一致收敛。

### 1.2　横向邻列

对整圆周作角平均后，不同列之间的 $n$ 次模式由一个径向矩和一个传播因子表示。保留 $n=1$，距本列 $l$ 个节距的单个邻列贡献为

$$
4t^2 L(t)^2 K_0(2\pi l/(dt)),\quad
L(t)=\int_0^1u\sin(\pi u)I_0\left(\frac\pi t R(u)\right)\,du .
$$

定义正则量 $R_*=\pi\sqrt{2\pi^2/t}\,e^{-\pi/t} L(t)$。薄层端，把 $I_0$ 展开至第一项修正，可得 $R_*(0)=1$，$R_*'(0)=(25/8-\pi^2/2)/\pi$。

整球端令 $\nu=\pi/t$，有 $t^2 L(t)=\int_0^t z\sin(\nu z)I_0(\nu\sqrt{1-z^2})\,dz$。若积分至 1，由调和函数 $I_0(\nu r)\sin(\nu z)$ 在球心的轴向导数，得到整球投影 $\nu/3$。当 $t=1$ 时上限处被积函数为零，改用整球投影还保留一阶导数。因此

$$
R_*(1)=\sqrt2\,\pi^3e^{-\pi}/3,\qquad R_*'(1)=(\pi-7/2)R_*(1).
$$

这四个数给出主公式使用的三次插值。继续用 $K_0$ 的大参数展开，取前四圈邻列，得到 $H_{\rm n}$。

## 2　薄层的有限反差修正

### 2.1　厚向方差

近外缘设 $s=(1-r)/t$，壁面为 $s=tu^2/2+\cdots$。用 $e_n=\sqrt2\sin(n\pi u)$ 作为界面模式。薄层极限的两侧 Dirichlet 至 Neumann 算子相同，特征值为 $n\pi$。将体积元 $1-ts$ 和边界位移对 $t$ 求一阶变分，两侧修正符号相反。焊料侧写作 $D_0-tD_1+\cdots$。

对给定界面值 $v$，向内的调和延拓为 $\sum v_n e^{-n\pi s}e_n(u)$。第一变分给出

$$
\langle v,D_1 v\rangle=\frac12\int_0^1 v^2du+
\int_0^1\frac{u^2}{2}\left[(v')^2-(D_0v)^2\right]du ,
$$

故 $(D_1)_{ij}=\tfrac12\delta_{ij}+2ij(-1)^{i+j}/(i+j)^2$。源为 $u$，取 $v=D_0^{-1}u$，则 $v_n=\sqrt2(-1)^{n+1}/(n\pi)^2$。依次计算三个矩

$$
\langle v,D_0v\rangle=a,\qquad
\langle v,D_1v\rangle=1/30,\qquad
\langle D_1v,D_0^{-1}D_1v\rangle=\frac{2S}{\pi^5}.
$$

第二式也见[绝热侧壁的薄层展开](solder-compact.md)。记 $H_n=\sum_{j=1}^n1/j$，$T_n=\sum_{j>n}1/j^2$。由 $D_1v$ 得

$$
S=\sum_{n=1}^\infty\frac1n
\left[\frac1{2n^2}+\frac{2H_n}{n}-2T_n\right]^2
=10\zeta(2)\zeta(3)-\frac{67}{4}\zeta(5).
$$

后一化简可按严格降序指标把乘积写成多重 zeta 值。展开平方，用 $\zeta(3,1,1)=\zeta(4,1)$，可得 $25\zeta(5)/4+22\zeta(4,1)+4\zeta(3,2)-10\zeta(2,3)$。代入权五的乘积关系即得上式。相关恒等式的推导方法见 [Bachmann 的多重 zeta 值讲义](https://www.henrikbachmann.com/uploads/7/7/6/3/77634444/mzv_2025_lecture_notes_v19.pdf#page=8)。

合并两侧算子时，界面响应的常数阶是 $1/2$，一阶修正是 $D_0^{-1}D_1$ 对应特征值乘 $-t/2$。因此方差的 $t^2$ 系数是

$$
V_0=\frac14\left[\frac{2S}{\pi^5 a}-\left(\frac1{30a}\right)^2\right]
=\frac14\left[\frac53-\frac{67\zeta(5)}{4\pi^2\zeta(3)}
-\left(\frac1{30a}\right)^2\right].
$$

### 2.2　面内单列

在横向单位梯度下，单个直圆柱的内外场分别为 $(1-\beta)r\cos\theta$ 和 $(r-\beta/r)\cos\theta$。把边界移到 $r=1+h(u)$，其中 $h=-t^2u^2/2-t^4u^4/8+\cdots$。由于上下绝热，非零高度模式为 $\cos(n\pi u)$。其内外径向因子分别是归一化到 $r=1$ 的 $I_1(n\pi r/t)$ 和 $K_1(n\pi r/t)$。

令 $J\cos(n\pi u)=(n\pi/t)\cos(n\pi u)$，$J1=0$。在 $r=1$ 处两侧法向导数的前两项分别为 $J-1/2$ 和 $-J-1/2$。扰动的首阶界面跳量为 $2\beta(h-\langle h\rangle)$。展开温度连续性和通量连续性到四阶，保留平均偶极。记 $p_\perp$ 为外场 $-\cos\theta/r$ 的系数，$\langle\cdot\rangle$ 表示对 $u$ 取平均，$h_z=t^{-1}\partial_u h$，可写为

$$
\begin{aligned}
p_\perp={}&\beta m+\beta^2(1+\beta)\langle hJh\rangle\\
&+\tfrac12\beta^3(\beta-3)\langle(h-\langle h\rangle)^2\rangle
+\beta^3(1+\beta)\langle h[(Jh)^2-h_z^2]\rangle+\cdots .
\end{aligned}
$$

到所需阶数，$\langle hJh\rangle=a t^3$，高度方差为 $t^4/45$。用 $Jh=(2t/\pi)\ln[2\cos(\pi u/2)]$ 得最后一个平均值为 $-t^4/45$。这给出

$$
1-\frac{m\beta}{p_\perp}
=\beta H_0/m+\beta^2 t^3
\left[a-\frac{5+\beta}{90}t+\cdots\right].
$$

由此确定 $D_\perp/t^3$ 在薄层端的值和斜率。

## 3　相切球链的端点矩

在 $t=1$ 时，单列是以 2 为中心距的一串单位球。用球谐在每个球心展开相邻球的衰减场。轴向加载保留方位数 0，面内取方位数 1，阶次 $n,l=1,3,5,\ldots$。用 [Legendre 生成函数](https://dlmf.nist.gov/14.7) 平移各衰减场，沿轴求和，得到

$$
W_{nl}=\binom{n+l}{n}\frac{\zeta(n+l+1)}{2^{n+l}},
\qquad W^\perp_{nl}=-\sqrt{\frac{nl}{(n+1)(l+1)}}W_{nl}.
$$

第一式的因子来自 $\sum_{j\ne0}|2j|^{-n-l-1}$。第二式由横向求导和对称归一化得到。球面上匹配温度和法向热流，单个球的逆散射系数为 $1+D_n/\delta$，$D_n=2+1/n$。于是轴向的偶极自身项为 $1-W_{11}=1-\zeta(3)/2$，归一化后 $x_0=(2-\zeta(3))/6$。乘以 $m(1)=2/3$ 即得 $H_0(1)$。

下面各和仅含 $n,l\ge3$ 的奇数阶。[编译期实现](../../src/solder/closed/moments.rs)在 63 阶截断相互作用的标量求和，未组装或求解 63 阶方程。因 $W_{n1}=(n+1)\zeta(n+2)/2^{n+1}$，高阶源项按指数衰减。

### 3.1　厚向

取 $w_n=W_{n1}$，$u_n=w_n/D_n$，$v_n=u_n-\sum_l W_{nl}u_l$。定义

$$
M_0=\sum_n w_nu_n,\quad M_1=\sum_n u_nv_n,\quad
M_2=\sum_n v_n^2/D_n .
$$

从高阶反射消元后的偶极逆响应展开得到 $x_{\rm eff}=x_0-(M_0\delta-M_1\delta^2+M_2\delta^3)/3+\cdots$。令

$$
V_1=M_0/3,\quad
c_1=\frac{M_1}{M_0}-\frac{V_1}{x_0},\qquad
c_2=\frac{M_2}{M_0}-\frac{2M_1}{3x_0}+\left(\frac{V_1}{x_0}\right)^2 .
$$

于是 $Y=1/x_{\rm eff}=1/x_0+(V_1/x_0^2)\delta(1-c_1\delta+c_2\delta^2+\cdots)$。令 $A_1=V_1/(6x_0^2)$，与主公式的对数项在 $t=1$、无邻列时匹配到三次，有

$$
B=c_1-A_1/2,\qquad C=\frac{c_2-B^2-BA_1-A_1^2/3}{B}.
$$

### 3.2　面内

令 $w_n=W^\perp_{n1}$，$u_n=w_n/D_n$，定义两个标量

$$
q=\sum_n w_nu_n,\qquad
a_\perp=\sum_n(2-D_n)u_n^2-2\sum_{n,l}u_nW^\perp_{nl}u_l .
$$

在用 $\beta$ 表示的散射方程中，高阶块的归一形式为 $D+\beta(2I-D-2W^\perp)$。以最低阶响应方向 $u$ 作一次投影，可得 $Q=4q/3$ 和 $A_\perp=a_\perp/q$，故 $D_1=Q/(1+\beta A_\perp)$。

为给出整球端的斜率，先从互不重叠一侧令球心距为 $2t$，每个 $W^\perp_{nl}$ 乘 $t^{-n-l-1}$。因此在 $t=1$，$w_n'=-(n+2)w_n$。逐项求导给出 $Q'$ 与 $A'_\perp$。用球链一侧的斜率来延拓截球是一个端点近似。

## 4　复现所需数值

下表给出足够辨认各项的有效位数。求解时使用上面的推导式计算常数，表中数值不作为输入。

| 常数 | 约值 | 描述 |
| --- | ---: | --- |
| $V_0$ | 0.00446404884 | 薄层厚向方差首项 |
| $V_1$ | 0.01112326690 | 球链厚向方差 |
| $B$ | 0.07862631636 | 厚向对数项的一阶分母系数 |
| $C$ | 0.14100156940 | 厚向对数项的二阶延拓系数 |
| $Q$ | 0.01695372203 | 面内投影幅值 |
| $Q'$ | −0.18106976607 | 幅值对球链半间距的导数 |
| $A_\perp$ | 0.21053142762 | 面内投影的反差系数 |
| $A'_\perp$ | −3.34293149119 | 反差系数对球链半间距的导数 |
