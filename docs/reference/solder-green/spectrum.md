# G4 的接触角谱隙与薄层阶数

[Green 方法](../solder-green.md) · [单列算子](axial.md) · [接触过渡](contact.md) · [计算截断](projection.md)

本节给出厚向反射和截断所需的几何常数。对 $0<t<1$，记 $\theta=\arccos t,\ \alpha=\pi-\theta,\ c=\sin\theta$。仍用上半胞。结论是
$$
\boxed{P_b\le P_{b,0}\le\left(\frac{3\pi}{2\theta}-1\right)P_s},
\qquad
\boxed{1-\frac{2\theta}{\pi}\le\sup\sigma(L_0)\le1-\frac{4\theta}{3\pi}.}
$$
因而对单列和方胞，在厚向加载的中面奇子空间内，正体谱下端都可保守地取为 $\gamma=2\theta/(3\pi)$。在小接触圆极限，单列的正谱下端与 $c$ 同阶。这里的谱指算子允许的谱，某个具体载荷的谱测度未必在每个谱点都有质量。

## 1. 反演将两侧送到共边楔域

以接触圆上一点 $(c,0,t)$ 为新原点，坐标取 $X=(x-c,y,t-z)$，$Y=X/|X|^2$。单位球内条件为 $|X|^2+2cX_1-2tX_3<0$。因此像空间中
$$
Y_3>0,\qquad tY_3-cY_1>\tfrac12\quad\text{为焊料一侧}.
$$
上端面变成 $Y_3=0$。中面 $X_3=t$ 变成球
$$
\left|Y-\left(0,0,\frac1{2t}\right)\right|=\frac1{2t}.
$$
两相都在该球外，球心恰在界面平面上。绕两平面的交线取柱坐标 $(\rho,\phi,\ell)$，以界面为角度零点。焊料楔角为 $\alpha$，基体楔角为 $\theta$。两侧各自从界面朝端面取正角度。局部镜像角 $\phi$ 相同的两点到上述球心等距。因而中面造成的零迹障碍物关于界面反射完全对称，这一步对能量比较很有用。

Kelvin 变量 $\widehat v(Y)=|Y|^{-1}v(X)$。代换并用 $\nabla_Y\cdot(Y/|Y|^2)=1/|Y|^2$，有
$$
\int|\nabla_X v|^2=\int|\nabla_Y\widehat v|^2+
\int_{\partial\widehat D}\frac{Y\cdot \widehat n}{|Y|^2}\widehat v^2\,dS_Y .
$$
非界面边界迹为零。物理面迹为 $h$，像面迹为 $\widehat h$，定义
$$
A=\frac12\int_\Gamma h^2\,dS_X
=\frac12\int_{\widehat\Gamma}\frac{\widehat h^2}{|Y|^2}\,dS_Y.
$$
焊料外法向使 $Y\cdot\widehat n=-1/2$，基体外法向反号。记两相的能量最小值为 $E_s,E_b$，像空间相应量加帽。这里略去共同的归一化系数，$b$ 取无限单列。于是
$$
E_s=\widehat E_s-A,\qquad E_b=\widehat E_b+A .
$$
可先对远离反演中心和无穷远的光滑截断证明，再在能量空间中取极限。三维单点的零容量允许去掉反演中心，外域用定温面的 Poincaré 不等式控制截断。反演后的球内把函数延拓为零。角向计算因此可以在完整楔域上做。

## 2. 用线性角函数比较两个最小能量

令 $h_\omega(\phi)=1-\phi/\omega$，$0<\phi<\omega$。对任意楔域函数 $v$，其端面值为 0，界面值是 $\widehat h$，按角度分部积分有
$$
\int|\nabla v|^2=\frac{M}{\omega}+
\int h_\omega^2|\nabla(v/h_\omega)|^2,\qquad
M=\int_{\widehat\Gamma}\frac{\widehat h^2}{\rho}\,dS_Y .
$$
这里柱坐标中的角向导数自带 $1/\rho$。先对端面附近光滑的零迹函数积分，角向 Hardy 不等式或一维近似给出一般情形。特别地 $M\le\alpha\widehat E_s$。

把焊料最优解 $\widehat v_s$ 限制到从界面起 $0<\phi<\theta$ 的部分，反射到基体，再乘 $h_\theta/h_\alpha$。障碍物对称保证该场满足中面零值。因 $\theta\le\alpha$，$0\le h_\theta\le h_\alpha$，基体剩余能量至多等于原焊料剩余能量。于是
$$
\widehat E_b\le \frac M\theta+\widehat E_s-\frac M\alpha
\le\frac\alpha\theta\,\widehat E_s .
$$
最后要恢复 Kelvin 边界项。对原焊料的任意扰动 $v$，用 $z+\epsilon$ 作正调和比较函数，
$$
|\nabla v|^2=(z+\epsilon)^2|\nabla(v/(z+\epsilon))|^2+
\partial_z\!\left(\frac{v^2}{z+\epsilon}\right).
$$
球面有 $n_z=z$，平面均为零迹，取 $\epsilon\downarrow0$ 得 $E_s\ge\int_\Gamma h^2=2A$。故
$$
 E_b\le\frac{\alpha}{\theta} E_s+
 \left(1+\frac{\alpha}{\theta}\right)A
 \le \left(\frac{3\pi}{2\theta}-1\right)E_s.
$$
限制到方胞只降低最小外能，因此该界对任意合法节距也成立。

在分相调和子空间，体算子 $A_{\rm vol}$ 的 Rayleigh 商为 $E_s/(E_s+E_b)$，$L$ 的商为 $1-2 E_s/(E_s+E_b)$。相内零界面迹的其余两个子空间分别只有谱点 0 和 1。全胞可分成中面奇、偶两类，本证明针对厚向加载所需的奇子空间。若取完整未施加中面奇性的空间，可改用[径向延拓](field.md)。上述正谱隙及收敛结论限于厚向响应参与的子空间。

## 3. 边缘给出相同量级的反向约束

在反演楔域中，交线距球心为 $1/(2ct)>1/(2t)$，因此足够靠近交线的区域没有障碍物。取像面迹
$$
\widehat h_\epsilon(\rho,\ell)=
\psi(\ell)\,f\left(\frac{\log(1/\rho)}{\log(1/\epsilon)}\right),
$$
其中 $\psi$ 为非零光滑紧支撑函数，$f$ 光滑且支撑在 $(1,2)$。它集中在 $\epsilon^2<\rho<\epsilon$。令楔内延拓为 $h_\omega\widehat h_\epsilon$。则 $M$ 正比于 $\log(1/\epsilon)$，径向与轴向附加能量分别是 $O(1/\log(1/\epsilon))$ 与 $O(\epsilon^2)$，$A=O(\epsilon)$。结合上一节的角向下界，$\widehat E_\omega=M/\omega+o(M)$。因此原侧能量比 $E_b/E_s\to\alpha/\theta$，得到 $\sup\sigma(L_0)\ge1-2\theta/\pi$。可将迹复制到互不相交的有限个对称位置，在局部小管中用相同的角能量夹逼。因此边缘的量级也与方阵对称性相容。这个试验序列没有证明上端恰等于局部值。

## 4. 直接给反射次数附上余项界

记 $\bar q=1-4\theta/(3\pi)$。由单列 Kelvin 非负谱和上式，$d\omega$ 支撑在 $[0,\bar q]$。于是
$$
0\le m-2\sum_{j=0}^{N-1}a_j-G_*=
\int x^N\,d\omega\le(m-G_*)\bar q^N .
$$
一般 $0\le\beta\le1$ 时，$Z_0$ 的同型 $N$ 项上近似误差不超过 $(m-G_*)\beta^{N+1}\bar q^N$。这是因为 $2a_j=\int(1-x)x^j\,d\omega$ 且 $(1-x)/(1-\beta x)\le1$。对制表时的单列的 $N\ge48/\theta$，$\bar q^N\le e^{-64/\pi}<1.422\times10^{-9}$。这是 **$Z_0$ 的绝对反射截断误差因子**，不涵盖求积、有限模式和快速投影，不能直接解读成 $k_z$ 的相对误差。对 $q,X$ 的预解式级数，在能量范数中可用 $(\beta\bar q)^N/(1-\beta\bar q)$ 乘相应源范数。

这一界还给出一个不依赖未证谱端假设的加速选择。直接把 [Chebyshev 预解式](field.md) 的正谱下端设为 $2\theta/(3\pi)$，高反差的最坏条件数至多 $3\pi/(2\theta)$。这里讨论的是连续算子。高次复合数值积分的非自伴误差仍应另外检查。

## 5. 薄层时可把整个谱压到零附近

第 2 节用 $z$ 作正调和函数。还可以改用
$$
H=I_0(x r/t)\sin(xz/t),\qquad 0<x<\pi .
$$
对其加正常数再取极限，平方展开给 $E_s\ge\int_\Gamma h^2\partial_n\log H$。在球面设 $p(b)=bI_1(b)/I_0(b)$。$p$ 递增，可由 $I_0$ 的正幂级数作概率权，得到对数导数的导数是指数的方差。$b\cot b$ 在 $(0,\pi)$ 递减。故
$$
\partial_n\log H=p(xr/t)+(xz/t)\cot(xz/t)\ge p(x c/t)+x\cot x.
$$
取 $P=\max\{1,p(x c/t)+x\cot x\}$，第 1 节的界面量 $A$ 至多为 $E_s/(2P)$，即
$$
\inf\sigma_{\rm positive}(A_{\rm vol})\ge
\frac{\theta}{\pi(1+1/(2P))},\qquad
q_*=\sup\sigma(L_0)\le1-\frac{2\theta}{\pi(1+1/(2P))}.
$$
直接取 $x=\pi/2$ 即得 $q_*=O(t)$。若只为求薄层首项上界，取 $x=\pi-\sqrt t$，由 $p(b)=b-1/2+O(1/b)$ 得
$$
\frac{2}{\pi}\le\liminf_{t\downarrow0}\frac{q_*}{t}
\le\limsup_{t\downarrow0}\frac{q_*}{t}\le\frac{5}{2\pi}.
$$
故各阶反射至少逐次多出一个 $t$ 的幂。这个结论也给出实际投影中除去 $t^4$ 的依据。

## 6. 贯通项的薄层系数

$z=t u$。在 $r\ge1/2$ 的球面内侧取宽为 $t$ 的环带（只需 $t$ 足够小）。对每一 $z,\varphi$ 用一维迹不等式，再用内部沿固定 $r$ 的 $z$ 向 Poincaré 不等式，得 $\|v\|_{L^2(\Gamma_+)}^2\le C t\int_{\Omega_s^+}|\nabla v|^2$。这里 $v$ 在中面为零，即使竖直线在球面终止亦可使用。$\int_{\Gamma_+}g^2=2\pi t^3/3$，故 $0\le m-Z\le m-G_*=O(t^3)$，对反差一致。

若固定 $d<1$，把界面局部拉伸为 $s=(1-r)/t$，$T=z-t^2 V$。局部首阶为两半条带的调和延拓，$V=0$ 于 $u=0,1$。共同迹为 $\beta\sum_{n\ge1}2(-1)^{n+1}\sin(n\pi u)/(n\pi)^2$，因为两侧各有相同的极限 Dirichlet-to-Neumann 特征值 $n\pi$。从球面提取量得到
$$
Z=m-\frac{4\zeta(3)}{\pi^3}\beta t^3+o(t^3).
$$
也可以直接从第一个单列矩核对。令 $z=t u,\ z'=t v$，对固定 $n$ 有
$$
\frac{I_0(\nu_n r_<)K_0(\nu_n r_>)}{t}\longrightarrow\frac1{2n\pi},
\qquad \int_0^1u\sin(n\pi u)\,du=\frac{(-1)^{n+1}}{n\pi}.
$$
在 $t$ 足够小时，核的绝对值不超过 $Ct n^{-1}\exp[-C'nt|u^2-v^2|]$。为了交换极限，可先对 $v$ 的正弦分部积分，固定 $u$ 的核分两段单调，乘 $v$ 后总变差仍为 $O(t/n)$。因此 $a_0/t^3$ 的逐模态贡献可由 $C/n^2$ 控制，代入[单列式](axial.md)得 $a_0/t^3\to2\zeta(3)/\pi^3$。由 $q_*=O(t)$ 得 $2\sum_{i\ge1}a_i=O(t^4)$，也有 $t^{-4}\sum_{j\ge1}D_j\beta^{j-1}=O(1)$，对 $0\le\beta\le1$ 一致。固定 $d<1$ 时邻列项指数衰减。系数表 `SHAPE` 在薄层端采用 $4\zeta(3)/\pi^3$，`REMAINDER` 先除以 $t^4$ 再作投影。
