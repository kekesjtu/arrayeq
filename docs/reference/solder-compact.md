# 截球的五阶分块近似

[精度和耗时](solder-reduction.md) · [无矩阵闭式近似](solder-closed.md) · [实现](../../src/solder/compact.rs)

`"method": "compact"` 适用于给出节距的 C4、BGA 满方阵。用少量满足边界条件的函数表示温度，在两相交界处只保留一组共享系数。材料内部的系数可以独立消去。**面内有 10 个系数，厚向有 14 个系数，程序实际分解的最大矩阵为 5×5**。它仍需要定阶求积。

| 方向 | 焊料内部 | 基体内部 | 共享界面 | 实际分解 |
| --- | ---: | ---: | ---: | --- |
| 面内 | 0 | 5 | 5 | 一次 5 阶局部消元，一次 5 阶界面求解 |
| 厚向 | 5 | 5 | 4 | 两次 5 阶局部消元，两次 4 阶界面求解 |

`compact`、`closed` 和默认方法 [`green`](solder-green.md) 均未用 FEM 反求参数。设计 `compact` 时参考了已有样本上的误差来比较展开方式和截断规模。采纳的基函数、阶数和极限间的插值是建模选择。文献支持所用数学工具，下面的截球试函数及组合式是本项目的推导。

## 1　公共约定

以焊后最大横径 $D$ 的一半为长度单位。节距为 $p$、层高为 $H$。定义

$$
d=D/p,\quad b=1/d,\quad t=H/D,\quad c=\sqrt{1-t^2},\quad
f_0=\pi d^2/4,\quad m=1-t^2/3,\quad f=f_0m .
$$

焊料热导率 $k_s$ 不低于基体热导率 $k_b$。令 $\lambda=k_b/k_s$、$\kappa=1/\lambda$。热导率以 W/(m·K) 计。几何取 $0<d,t<1$。由镜面对称，只解 $[0,b]^2\times[0,t]$。加载方向施加单位宏观温度梯度，两端等温，其他面绝热。界面为 $\Gamma$，法向从焊料指向基体。两相均匀、各向同性、理想接触，与[显式 FEM](../arrayeq使用说明/fem.md)边界相同。

依据 [Cherkaev 第 2 章的 Dirichlet 变分原理](https://www.math.utah.edu/books/vmso/chapter02.pdf#page=9)，真实温度场使 $\int k|\nabla T|^2dV$ 最小。记界面系数为 $a$，只在本相内变化的系数为 $v$，局部能量为

$$
a^\mathsf T A a+2a^\mathsf T Bv+v^\mathsf T C v .
$$

令 $v$ 的导数为零，得到 $Cv=-B^\mathsf T a$。代回只需计算 $A-BC^{-1}B^\mathsf T$。实现中只存各分块，用 Cholesky 前代求逆二次型。求解失败会报错。

## 2　面内从温度中提出 x

沿 $x$ 加载，取 $T=x(1-q)$。在 $x=b$ 令 $q=0$，在 $x=0$ 要求 $q$ 有界。利用恒等式

$$
|\nabla T|^2=\partial_x[x(1-q)^2]+x^2|\nabla q|^2
$$

按相积分。单位球面上 $n_x=x$。体积为 $V=b^2t$，所以

$$
\frac{k_x}{k_b}=1+\frac{1}{V}\min_q
\left[
(\kappa-1)\int_\Gamma x^2(1-q)^2\,dS+
\kappa\int_{\Omega_s}x^2|\nabla q|^2\,dV+
\int_{\Omega_b}x^2|\nabla q|^2\,dV
\right].
$$

这一步将均匀基体的能量单独提出。强反差下，焊料趋于等温，界面上的 $q$ 趋近 1。公式保留了非负的能量项，可避免两个很大的导热率相减。

### 2.1　焊料只需求表面积分

记 $X=x^2,Y=y^2,Z=z^2,R=X+Y+Z$。取五个函数

$$
\phi=\left(1,\ X-3Y,\ X-3Z,\ X^2-10XZ+5Z^2,\ P_h\right)^\mathsf T .
$$

前四个分别对应线性、三次和五次调和多项式。最后一个模式描述窄间隙附近的温度变化。令

$$
h=b-\sqrt{b^2-1}=\frac{d}{1+\sqrt{1-d^2}},\qquad
R_\pm=\sqrt{(1\pm hx)^2+h^2(Y+Z)} .
$$

$h$ 是镜像和单位球反演组合的内侧不动点，满足 $h=1/(2b-h)$。选取位于 $x=\pm 1/h$ 的一对反号源，减去与已有模式重复的低阶部分。

$$
P_h=\frac{1}{h^4}
\left[\frac{2}{R_+ R_-(R_++R_-)}-1-h^2\left(X-\tfrac32(Y+Z)\right)\right].
$$

[源码](../../src/solder/compact/lateral.rs)用有理化余项计算，避免小 $h$ 时的相消。五个 $x\phi_i$ 都在焊料内调和，因此 $\nabla\cdot(x^2\nabla\phi_i)=0$。设

$$
L_{ij}=\frac1V\int_\Gamma x^2\phi_i\phi_j\,dS,\qquad
S_{ij}=\frac1V\int_{\partial\Omega_s}x^2\phi_i\partial_n\phi_j\,dS .
$$

格林公式把焊料体积分化为 $S$。只在球面和端面接触盘求积，前者的面积元为 $d\theta\,dz$，后者为 $r\,dr\,d\theta$。常数模式给出 $S_{i1}=0$。

### 2.2　基体和邻近镜像

设 $\mathbf r=(x,y,z)$。在基体中延拓界面模式为 $D(\mathbf r)\phi_i(\mathbf r/R)$，其中

$$
D=\frac{b^2-X}{(b^2-1+Y+Z)R}.
$$

$D$ 在球面等于 1，在热端 $x=b$ 为零。再用 $U=D(1-1/R)$ 构造五个界面上为零的内部模式

$$
U,\quad U(1-1/R),\quad UR I_x,\quad UR I_y,\quad UR I_z,\qquad
I_j=\left|\mathbf r-2l_j\mathbf e_j\right|^{-3}+
    \left|\mathbf r+2l_j\mathbf e_j\right|^{-3}
$$

其中 $l_x=l_y=b$、$l_z=t$。镜像只提供试函数的空间形状，各项幅值由变分方程给出。对 $x^2|\nabla q|^2/V$ 做体积分，并消去这五项，记得到的界面矩阵为 $B$。令 $\mathbf e=(1,0,0,0,0)^\mathsf T$，最优界面系数和导热率为

$$
C=S+\lambda B+(1-\lambda)L,\qquad
C a=(1-\lambda)L\mathbf e,\qquad
\boxed{k_x=k_y=k_b(1+\mathbf e^\mathsf T B a)} .
$$

最后一步用了 $S\mathbf e=0$。两个扇区各取 $\theta\in[0,\pi/4]$，交换 $x,y$ 生成另一侧。高度用 $z=\sin(u\arcsin t)$，径向取 $r=\sqrt{1-z^2}+s^2(b/\cos\theta-\sqrt{1-z^2})$。$s,u\in[0,1]$。各轴均用 8 点 Gauss–Legendre 规则。

## 3　两种方法共用的绝热侧壁形状因子

把基体热导率取零，令半球段两定温面的温差为 $t$。记焊料单独贡献 $k_s f_0 G(t)$，则整圆截面上通过半球段的总热流为 $\pi k_s G$。以下是 [`isolated`](../../src/solder.rs) 采用的形式渐近匹配。该函数只需标量运算。

### 3.1　薄层端

取柱坐标 $r,z$，在外缘设 $s=(1-r)/t,\ u=z/t$。球面位于 $s=t u^2/2+O(t^3)$，轴对称能量的径向权重为 $1-ts$。在直壁极限，单位梯度场 $T=z$ 的法向余量为 $tu$。以 $t^2$ 为扰动温度尺度，首项的半条带问题为

$$
V_{ss}+V_{uu}=0,\quad V(s,0)=V(s,1)=0,\quad -V_s(0,u)=u,\quad V(\infty,u)=0 .
$$

这里取 $T=z-t^2 V$。分离变量得到

$$
V=\sum_{n\ge1}\frac{2(-1)^{n+1}}{(n\pi)^2}
e^{-n\pi s}\sin(n\pi u),\qquad
E_0=\int_0^1u V(0,u)\,du=\frac{2\zeta(3)}{\pi^3}.
$$

向内移动外缘 $tu^2/2$ 并保留体积元的一阶项。因首阶场已满足驻值条件，求一阶能量变化时可固定 $V$。由 $V_u(0,u)=2\ln[2\cos(\pi u/2)]/\pi$ 得

$$
E_1=-\frac1{10}+\frac12\int_0^1u^2 V_u(0,u)^2du+
\int_0^\infty\int_0^1 s|\nabla V|^2du\,ds
=-\frac1{10}+\frac{11}{90}+\frac1{90}=\frac1{30}.
$$

圆周与截面面积之比给出因子 2，因此

$$
G(t)=m-2t^3(E_0+tE_1)+o(t^4)
=1-\frac{t^2}{3}-\frac{4\zeta(3)}{\pi^3}t^3-\frac{t^4}{15}+o(t^4).
$$

### 3.2　小接触圆端

半空间等温圆盘的扩散热阻为 $1/(4k_s c)$，可参见 [Yovanovich 式 (47)](https://www.mhtlab.uwaterloo.ca/pdf_papers/mhtl74-3.pdf#page=10)。据此有 $G\sim 4tc/\pi$。还需要球面弯曲产生的对数项。

令 $k_s=1$，总热流归一成 $2\pi$。在接触盘以外，先把两极视作点源和点汇。令 $r_\pm$ 为到北极和南极的距离。单位球的奇次 Legendre 级数求和给出外解

$$
T_{\rm out}=\frac1{r_+}-\frac1{r_-}+
\frac12\ln\frac{1+z+r_-}{1-z+r_+}.
$$

在北极附近用接触半径缩放，取 $\rho=r/c,\ y=(t-z)/c,\ R_*=\sqrt{\rho^2+y^2}$。内解记为 $c^{-1}U_0+U_1+\cdots$。$U_0$ 为平面上单位盘的半空间解，盘上为 $\pi/2$，盘外平面为 $\arcsin(1/\rho)$。球面在盘外为 $y=c(\rho^2-1)/2+\cdots$，绝热条件的一阶项给出

$$
\partial_y U_1(\rho,0)=
\frac{1}{\rho}\partial_\rho\left[\rho\,\frac{\rho^2-1}{2}\,\partial_\rho U_0\right]
=-\frac{1}{2\sqrt{\rho^2-1}} .
$$

匹配外解的常数项得到 $U_1\sim C-\tfrac12\ln(R_*+y)$，其中 $C=\tfrac12\ln(4/c)-\tfrac12$。在半径为 $L$ 的半球内对 $U_0,U_1$ 用格林互易关系。盘外平面贡献 $\pi(1+\ln L)+o(1)$，远半球贡献 $2\pi(C-\ln 2-\tfrac12\ln L)+o(1)$，两项中的 $\ln L$ 抵消。故盘上 $U_1=C-\ln 2+\tfrac12=-\tfrac12\ln c$。据 $2t/G=T_{\rm disk}$ 得

$$
G^{-1}=\frac{\pi}{4c}-\frac14\ln c+o(1),\qquad c\to0 .
$$

### 3.3　合并两个极限

提取小圆端的两项，按 $t$ 展开剩余量 $(G^{-1}-\pi/(4c)+\ln c/4)/c$。常数和二至四次系数依次为

$$
p_0=1-\frac{\pi}{4},\qquad p_2=\frac{17}{24}-\frac{\pi}{4},\qquad
p_3=\frac{4\zeta(3)}{\pi^3},\qquad p_4=\frac{107}{180}-\frac{\pi}{4}.
$$

选择一个分母为一次式的有理延拓，匹配这些系数。

$$
\boxed{\widehat G(t)=
\left[\frac{\pi}{4c}-\frac14\ln c+
c\left(p_0+t^2\left(p_2+\frac{p_3t}{1-p_4t/p_3}\right)\right)\right]^{-1}}
$$

它是绝热侧壁形状因子的近似式。有限基体下还需计算热量在两相之间的分配。

## 4　厚向只在球面匹配四个模式

用 [NIST 扁球坐标](https://dlmf.nist.gov/30.14)，把焦圈放在接触圆上。径向坐标满足 $r^2=(c^2+\xi^2)(1-\eta^2)$，距接触端面的距离为 $t-z=\xi\eta$。记 $a=1+t$，令 $\xi=\sqrt{at}\,u,\ \eta=\sqrt{t/a}\,v$，得到

$$
r^2=(c^2+at u^2)(1-tv^2/a),\qquad z=t(1-uv).
$$

球面为 $u=v$，中面为 $uv=1$，接触端面的焊料和基体分别为 $u=0$ 和 $v=0$。只取角向常数模式，保留方壁 $r=b/\cos\theta$ 作为积分上限。这一步舍去了方形外壁导致的角向温度变化。

取 $p(u)=\operatorname{asinh}(u\sqrt{t/(1-t)})/\operatorname{asinh}\sqrt{t/(1-t)}$。焊料扰动基函数为 $(1-uv)p^j$，基体乘 $v/u$。取 $j=1,\ldots,4$，两相在界面上的取值相同。各自再增加五项，前三项乘 $v-u$，前两项另乘 $(v-u)^2$。这些项只影响相内温度。

对任一模式组合 $\psi$，单位角度的无量纲能量形式为

$$
\int\left[(1-t+tu^2)\psi_u^2+(1+t-tv^2)\psi_v^2\right]\,du\,dv .
$$

先各自消元，得四阶焊料矩阵 $S$ 和基体矩阵 $B$。因只取比值，载荷可省略共同因子，写作

$$
g_j=\int_0^1 u(1-u^2)^2p(u)^j\,du,\qquad
R_\lambda=\frac{g^\mathsf T(S+\lambda B)^{-1}g}{g^\mathsf TS^{-1}g}.
$$

直接使用有限基底会把绝热侧壁时的幅值误差带入所有高反差算例。改用 $\widehat G$ 给出幅值，保留两相能量之比来描述有限基体的作用。

$$
\boxed{k_z=k_b+(k_s-k_b) f_0\big[m-(1-\lambda)(m-\widehat G)R_\lambda\big].}
$$

$\lambda\to0$ 时 $R_\lambda\to1$，恢复绝热通道。$\lambda\to1$ 时修正为二阶量，恢复真实体积分数的一阶系数。替换幅值、角向截断和数值求积均会引入近似，厚向结果无严格的上下界保证。

[厚向实现](../../src/solder/compact/axial.rs)按中面和外壁的交点分区。角向使用三点、子午截面各用八点 Gauss–Legendre 规则。没有建立有限元网格。

## 5　降到几阶合适

在同样的 550 条记录上，按下列顺序保留模式。记每个局部块允许的最大阶数为 $n$。这是对所选函数族的敏感性试验，不保证同阶的其他函数族也有相同表现。

- 面内界面按常数、两反号点源、$X-3Y$、$X-3Z$、$X^2-10XZ+5Z^2$ 的顺序取前 $n$ 项。第二项取 $2/[R_+R_-(R_++R_-)]-1$。加入两个三次调和模式后，可按第 2 节的公式消去低阶部分，空间不变。
- 面内基体局部模式按 $U$、$UR I_z$、$UR I_y$、$U(1-1/R)$、$UR I_x$ 的顺序取前 $n$ 项。这样小阶数也包含端面的镜像。
- 厚向界面保留前 $\min(n,4)$ 项。两相各取前 $n$ 个内部模式，先保留乘 $v-u$ 的三项，再加入乘 $(v-u)^2$ 的两项。

以 FEM 10 为参照，表中是绝对相对偏差的平均和最大值。只改变试函数子空间，求积规则和材料相同。

| 局部块最大阶数 | 面内平均 (%) | 面内最大 (%) | 厚向平均 (%) | 厚向最大 (%) |
| ---: | ---: | ---: | ---: | ---: |
| 1 | 1.3038 | 9.1337 | 0.4351 | 10.8764 |
| 2 | 0.3742 | 1.6225 | 0.0998 | 0.9962 |
| 3 | 0.1317 | 0.4971 | 0.0529 | 0.3691 |
| 4 | 0.0506 | 0.3221 | 0.0325 | 0.2723 |
| 5 | 0.0404 | 0.1618 | 0.0303 | 0.2714 |

第 4 阶到第 5 阶主要改善了密排下的面内结果。`compact` 固定用最后一行，CLI 无需输入阶数。可选方法 [`closed`](solder-closed.md) 由极限与矩构造，运行时省去了矩阵分解，和本表的单模式截断有不同的误差来源。
