# 贯通项的圆盘扩散热阻与有限部

[Green 方法](../solder-green.md) · [厚向 G4](axial.md) · [接触内解](contact.md)

## 1. 结论和比较场

以单位球上半截段 $\mathcal D_c=\{|x|<1,\ 0<z<t\}$ 为域，$t=\sqrt{1-c^2}$。中面温度为 0，接触盘温度为 1，自由球面为自然边界。取其最小能量 $E_c$，$G_*=t E_c/\pi$。下文证明
$$
\boxed{E_c=4c-\frac{4c^2}{\pi}\log(1/c)+o(c^2)},\qquad
\boxed{\frac1{G_*}=\frac{\pi}{4c}-\frac14\log c+o(1)}.
$$
第二式中特别重要的是余项趋于 0，不能只从圆盘半空间解推出这一点。

令 $A=2/\pi$，$U_c(r,y)$ 表示[接触区的圆盘解](contact.md)，采用扁球坐标有
$$
U_c=A\arctan(c/\xi),\quad
\xi^2=\frac{r^2+y^2-c^2+L}{2},\quad
L=\sqrt{(r^2+y^2-c^2)^2+4c^2 y^2}.
$$
取 $U_\pm=U_c(r,t\mp z)$，$F_c=U_+-U_-$，$\alpha_c=U_c(0,2t)=Ac/2+O(c^3)$。$F_c$ 在中面为零，盘上等于 $1-\alpha_c+O(c^3)$。为使试温严格可行，在上盘附近补
$$
b_c=[U_c(r,2t)-\alpha_c]\psi(r/c)\psi((t-z)/c)
$$
其中光滑截断 $\psi$ 在 $[0,1]$ 为 1，在 $[2,\infty)$ 为 0。远盘势在轴线上径向一阶导数为 0，二阶导数为 $O(c)$，故 $|b_c|=O(c^3),\ |\nabla b_c|=O(c^2),\ \|\nabla b_c\|_2=O(c^{7/2})$。试温 $W_c=(F_c+b_c)/(1-\alpha_c)$ 满足两个定温条件。

$F_c$ 调和，盘上 $\int\partial_n U_+=4c$，$\partial_n U_-=O(c)$。中面无贡献。记 $\Gamma_c$ 为球面部分，外法向指向球外。由 Green 公式，设
$$
I_c=\frac{1}{(Ac)^2}\int_{\Gamma_c}F_c\partial_n F_c\,dS .
$$
则
$$
\int_{\mathcal D_c}|\nabla W_c|^2
=\frac{4c}{1-\alpha_c}+(Ac)^2 I_c+o(c^2)
=4c+(Ac)^2(\pi+I_c)+o(c^2).
$$
用了 $I_c=O(\log(1/c))$，由下一节得到。$b_c$ 交叉项至多 $O(c^4)$，因两个圆盘势各自的总能量不超过 $4c$。圆盘边缘的根号奇性可积，也可先切去小管再取极限。

## 2. 球面的对数有限部

以 $N$ 为北极，$r_\pm=|x\mp N|$，$\Psi=1/r_+-1/r_-$。在球面上远离北极的任何紧集，
$$
F_c/(Ac)\to\Psi,\qquad \partial_nF_c/(Ac)\to-\Psi/2 .
$$
第二式由球面径向导数直接给出。固定小的 $r_0>0$，令 $z_0=\sqrt{1-r_0^2}$。在 $0\le z\le z_0$ 上，$\Psi^2=(1-z^2)^{-1}-(1-z^2)^{-1/2}$，故该段对 $I_c$ 的极限为
$$
-\pi(\operatorname{atanh} z_0-\arcsin z_0)
=-\pi[\log(2/r_0)-\pi/2]+o_{r_0}(1).
$$

对 $c<r<r_0$ 写 $B=r^2-c^2$，$y=t-z=B/(t+z)$，$L=B(1+O(r^2))$，$\xi^2=B(1+O(r^2))$，这些式子对 $r\downarrow c$ 一致。由显式圆盘势
$$
\frac{\partial_r U_c}{Ac}=-\frac{r\xi}{(c^2+\xi^2)L},\qquad
\frac{\partial_y U_c}{Ac}=-\frac{y}{\xi L}.
$$
球面法向导数为 $r\partial_r-z\partial_y$。对上盘合并两项，远盘部分光滑有界，得
$$
\frac{F_c}{Ac}=\frac{\arcsin(c/r)}{c}+O(1),\qquad
\frac{\partial_n F_c}{Ac}=-\frac{1+O(r^2)}{2\sqrt B}+O(1).
$$
这里 $\arctan(c/\sqrt B)=\arcsin(c/r)$，将 $\xi$ 换成 $\sqrt B$ 的势误差为 $O(r)$。以 $2\pi r\,dr/z$ 作面积元，非主项积分一致为 $O(r_0)$，可由 $\arcsin(c/r)/c\le\pi/(2r)$ 检查。内段主项令 $v=r/c$，$L_0=r_0/c$，
$$
-\pi\int_1^{L_0}\frac{v\arcsin(1/v)}{\sqrt{v^2-1}}dv
=-\pi[\sqrt{L_0^2-1}\arcsin(1/L_0)+\log L_0].
$$
先取 $c\to0$，再取 $r_0\to0$，两个截断半径的对数抵消，
$$
I_c=-\pi[\log(2/c)+1-\pi/2]+o(1).
$$

## 3. 剩余能量的极限

令精确焊料解为 $U_*$，$e_c=(U_*-W_c)/(Ac)$。因试温和真解具有相同端面迹，按驻值正交性
$$
E_c=\int|\nabla W_c|^2-(Ac)^2\int|\nabla e_c|^2.
$$
将 $e_c$ 向上方球帽零延拓到固定单位上半球 $\mathcal B^+$。零盘迹保证这是 $H^1$ 延拓。在固定半球的中面零迹空间内，令 $V_c$ 为在 $z>t$ 的球帽中恒零的闭子空间。$c\downarrow0$ 时这些子空间递增，且并集稠密。对光滑函数只需在北极半径 $2c$ 邻域切为 0，截断梯度的能量代价为 $O(c)$，一般函数由稠密性逼近。

记 $g_c=-\partial_nF_c/[Ac(1-\alpha_c)]$，向缺失球帽延拓为零。第二节给出 $g_c\to\Psi/2$ 在上半球面的 $L^{4/3}$ 中强收敛。具体地，近极点的 $4/3$ 次幂积分由常数乘 $\int_c^{r_0}(r^2-c^2)^{-2/3}r\,dr+O(r_0^2)=O(r_0^{2/3})$ 一致控制，其余区域一致收敛。结合 $H^1\to L^4$ 迹定理，残量右端在对偶范数中收敛。$b_c$ 引起的对偶误差为 $O(c^{5/2})$。

因此 $e_c$ 在梯度范数下强收敛到半球内调和、中面为零、球面外法向导数为 $\Psi/2$ 的解 $H$。事实上，先在 $V_c$ 内用极限右端求解，所得正是 $H$ 在 $V_c$ 的能量正交投影。投影误差因稠密性趋零，再叠加右端误差即可。这一步只用连续空间，未作有限维变分求解。

## 4. 奇次球谐的精确求和

以 $R'=|x|,\ \mu=z/R'$ 记球坐标。Legendre 生成函数给出球面上 $\Psi/2=\sum_{j\ {\rm odd}}P_j(\mu)$ 的 Abel 表达，将法向导数除以球谐阶数得到
$$
H=\sum_{j=1,3,\ldots}\frac{(R')^j}{j}P_j(\mu),\qquad
\int_{\mathcal B^+}|\nabla H|^2
=2\pi\sum_{j=1,3,\ldots}\frac{1}{j(2j+1)}.
$$
可先在系数上乘 $\rho^j$，$0<\rho<1$。边界源由到两极距离的倒数控制，在 $L^{4/3}$ 收敛，能量级数也绝对收敛。用 $1/[j(2j+1)]=1/j-2/(2j+1)$，将 $j=2m+1$ 的两项都写成分母次数以 4 递增的积分，合并得
$$
\sum_{m\ge0}\left(\frac1{2m+1}-\frac2{4m+3}\right)
=2\int_0^1\frac{x-x^2}{1-x^4}\,dx
=\int_0^1\left(\frac{x+1}{1+x^2}-\frac1{1+x}\right)dx
=\frac{\pi}{4}-\frac{\log2}{2}.
$$
于是 $\int|\nabla H|^2=\pi^2/2-\pi\log2$。回代试温能量，
$$
\pi+I_c-\int|\nabla H|^2
=-\pi\log(1/c)+o(1).
$$
三个常数来源分别是对侧圆盘带来的归一化、球面的局部与外部积分、球谐剩余能量。它们的有限部分恰好相消。最后 $t=1+O(c^2)$，求逆即得第一节结论。该结论为有限公式提取 $\pi/(4c)$ 和 $-\log(c)/4$ 提供了独立依据。
