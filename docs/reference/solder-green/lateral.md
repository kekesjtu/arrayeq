# 面内 X16 的完整推导

[Green 方法](../solder-green.md) · [混合边界与温度场](field.md) · [窄隙延拓](narrow.md) · [制表](projection.md) · [Rust 求值](../../../src/solder/green/lateral.rs)

沿用 $t,d,\ell,f_0,m,f,\lambda,\beta$ 和半带配对 $[\ ,\ ]$。本页 $K=k_x/k_b$，$g=x|_\Gamma$，$P_s x=g$，$[g,x]=m$。因此 $[x,\sigma]=\delta(m-[g,w])$，即 $K=1+f_0[x,\sigma]$。下面依次求单列响应、晶格传播与返回标量，最后才作有限投影。

## 1. 保留真实的绝热截面

先只去掉 $x,y$ 外壁，得到水平无穷、$0<z<t$ 顶底绝热的辅助柱层。我们始终限制在奇 $x$、偶 $y$ 的子空间，故没有对数远场的常数障碍。以 $P_{b,0}$ 表示其外部导纳，$S=(P_s+P_{b,0})^{-1}$，$L=I-2SP_s$。这些符号只指辅助问题。截面仍是半径 $r(z)=\sqrt{1-z^2}$ 的真实球面。

**Kelvin 比较。** 在焊料内取给定迹的最小能量延拓 $v$。对外点 $X$ 取 $Y=X/|X|^2$，试函数 $|Y|v(Y)$。反演后的外域在球内且 $0<Y_z<t|Y|^2$。变换能量密度为

$$
|\nabla v|^2+\operatorname{div}\left(\frac{Y}{|Y|^2}v^2\right).
$$

单位球面给 $+v^2$，$Y_z=0$ 给零，$Y_z=t|Y|^2$ 处 $Y\cdot n/|Y|^2=-t$。远点可先截断再取极限，原点附近的调和延拓光滑。绝热面是自然条件，试函数无需预先满足法向导数。故在表面配对中

$$
P_{b,0}\le P_s+I.
$$

在第 $j$ 个角阶，子午振幅 $V$ 的径向与角向能量满足
$$
\int_0^{r(z)}\left[(V_r)^2+\frac{j^2}{r^2}V^2\right]r\,dr
=\int_0^{r(z)}(V_r-jV/r)^2 r\,dr+j V(r(z),z)^2.
$$
因此 $P_s\ge j I$。结合前式，$L$ 在 $S^{-1}$ 能量中自伴，谱在 $[-1,1/(2j+1)]$ 内。令 $D_L=(I+3L)/4,\ v=4\beta/(3+\beta)$，则

$$
\boxed{(I-\beta L)^{-1}=\frac{3}{3+\beta}\sum_{r\ge0}v^r D_L^r,\qquad\|D_L\|\le1/2.}
$$

第 $N$ 次后算子余量不超过 $3(v/2)^{N+1}/[(3+\beta)(1-v/2)]$。这个加速对 $0\le\beta\le1$ 有效，不依赖接触圆大小。厚向截面是定温，本节反演得到的自然边界不等式不能直接搬回去。

## 2. 在半径 1 的辅助圆柱上组织反射

令 $n\ge0,\ j=1,3,\ldots,\ \nu=n\pi/t$。基函数和导纳和定义为

$$
\begin{aligned}
H_{0j}&=r^j\cos(j\varphi),& W_{0j}&=2j,\\
H_{nj}&=\sqrt2\cos(\nu z)\cos(j\varphi)I_j(\nu r)/I_j(\nu),&
W_{nj}&=1/[I_j(\nu)K_j(\nu)]\quad(n>0).
\end{aligned}
$$

$K_j$ 在本节表示第二类修正 Bessel 函数。圆柱上基按 $d\varphi\,dz/(\pi t)$ 正交归一。$H$ 取这些调和函数在球带上的迹，$U=HW^{-1/2}$，$e$ 为 $(0,1)$ 的单位坐标，$x=\sqrt2 Ue$。令 $P_i$ 为均匀内柱导纳，$P_e$ 为无界外柱衰减导纳，$P_o$ 为方壁与圆柱之间的实际外导纳。导纳包含柱半径权。本题半径为 1。

对柱外的同质区域作能量消元。给定一个球面源，内柱零边值的势记为 $S_D$。叠加齐次柱内调和场，并以柱面两侧法向平衡确定迹，得到

$$
S=S_D+UU^*,\qquad S_\square=S-U B U^*,\qquad
B=I-W^{1/2}(P_i+P_o)^{-1}W^{1/2}.
$$

圆柱和球带在赤道相切，可先取半径 $1+\epsilon<\ell$，再取迹极限。等价地，把内部零边值的源直接按能量对偶定义。$P_i+P_e=W$ 来自 Wronskian。圆柱只作基函数的计算界面，方壁仍通过 $P_o$ 完整出现。

定义入射到反射的系数算子

$$
A_\beta=\delta U^*(I+\delta P_s S)^{-1}P_sU
=2\beta U^* P_s(I-\beta L)^{-1}U.
$$

这是与体算子 $A$ 不同的量。对给定入射场 $h=Uq$，其二次型为以下最小能量，体积积分除以 $\pi t$，

$$
\min_v\left[\int_{\rm slab}|\nabla v|^2+
\delta\int_{\Omega_{s,+}}|\nabla(h+v)|^2\right]/(\pi t).
$$

第一项积分在无界半柱层，第二项只在球带内部。扩大导体至整个单位圆柱只会提高最小值。满柱各模态给 $\delta p/(W+\delta p)$，其中 $p=j$ 或 $\nu I_j'(\nu)/I_j(\nu)$。用 $\log r$ 变量，外柱势项 $\nu^2 r^2+j^2$ 在 $r\ge1$ 不小于 $\nu^2+j^2$，内柱则不大于它，故 $p\le\sqrt{\nu^2+j^2}\le W-p$。于是 $0\le A_\beta\le\beta I$，在 $\beta=1$ 按单调极限解释。

## 3. 零模中的条件收敛项

设正方格点为 $b=(b_1,b_2)\in\mathbb Z^2$，写 $b=|b|e^{i\theta_b}$，实际中心距为 $2\ell|b|$。横向镜像延拓等价于同向偶极的周期阵列。零高度核为二维周期对数 Green 函数。设 $S_h=\sum_{b\ne0}(b_1+i b_2)^{-h}$，$h\ge4$，有 $4\nmid h$ 时 $S_h=0$。扣除自由空间项后，对数核的正则部含 $|X_\perp-Y_\perp|^2/(4\cdot4\ell^2)$，因为 $-\Delta G_{\rm per}=\delta_0-1/(4\ell^2)$。其余二次谐多项式由四重对称消失。

此二次项的交叉项为 $-x x'/(8\ell^2)$ 及对应的 $y y'$。按圆周角投影，再乘上 $W_{01}=2$ 和 $B$ 定义中的负号，得到 **$B_{01,01}=\pi d^2/4=f_0$**。这是宏观边界条件选定的偶极项，不能直接对条件收敛的 $S_2$ 做对称截断。展开其余对数得

$$
B_{0j,0k}= f_0 \mathbf1_{j=k=1}
+\mathbf1_{4\mid j+k}\sqrt{jk}\,\frac{(j+k-1)!}{j!\,k!}
(d/2)^{j+k} S_{j+k}.
$$

指示为零的项直接省略。可用正方格 Weierstrass 方程 $\wp''=6\wp^2-g_2/2$ 的系数比较计算 $S_{4r}$。置 $u_r=(4r-1)S_{4r}$，

$$
u_1=\frac{3\Gamma(1/4)^8}{960\pi^2},\qquad
u_r=\frac{6\sum_{h=1}^{r-1}u_hu_{r-h}}{(4r-2)(4r-3)-12}\quad(r\ge2).
$$

薄层极限只剩这一高度块。其结构与 [Godin 的周期圆柱解](https://arxiv.org/abs/1201.1419) 相符。这里的 $f_0$ 包含横向占比，不能换为球带体积分数 $f$。

## 4. 非零高度与格点和

径向核分离后，对非零高度只需对 $K_0(\nu|X_\perp-Y_\perp-2\ell b|)$ 使用两次加法定理。奇方位阶使镜像平移的交叉项带负号，该号已包含于 $B$ 的定义。高度间无混合。定义

$$
\mathcal T_h(\nu,d)=\sum_{b\ne0}K_h(2\nu\ell|b|)\cos(h\theta_b),\quad
s_j=I_j(\nu)/K_j(\nu).
$$

则
$$
B_{nj,nk}=\sqrt{s_js_k}\,[\mathcal T_{j+k}+\mathcal T_{|j-k|}],\qquad n>0 .
$$

对于奇 $j,k$，两个角标恰有一个是 4 的倍数。任一固定模态的和绝对收敛。[lattice.py](../../../tools/green/lattice.py) 在近邻用对数 Bessel 比值，在远邻按正方格对称类相加。角标 $\ge160$ 时，仅保留四个最近邻，利用 $x^hK_h(x)$ 递减得其余各项相对四近邻至多为 $\sum_{|b|>1}|b|^{-h}/4$。高度与角阶同时增大的总截断误差采用单独加密检查。

## 5. 只留下一个标量

令 $y=U^*\sigma/\sqrt2$。把 $S_\square=S-UBU^*$ 代入 [界面通量条件](field.md)，得 $y=A_\beta(e+By)$，$K=1+2 f_0 e^\top y$。先剥离零高度偶极项，置

$$
B'=B-f_0ee^\top,\quad
g_{\rm ret}=e^\top A_\beta (I-B'A_\beta)^{-1}e .
$$

回代偶极项即得到精确式

$$
\boxed{\frac{k_x}{k_b}=\frac{k_y}{k_b}=
\frac{1+f_0g_{\rm ret}}{1-f_0g_{\rm ret}}.}
$$

这个分式是多次返回的精确消元，$g_{\rm ret}$ 本身包含无穷多次反射。对它的倒数余项再作有限次正交投影，才得到后面的闭式近似。高反差时 $A_1$ 有界且由单列级数直接代入，一般没有与 $\kappa$ 成正比的贯通项。等价地 $K_\infty=1+f_0[x,S_\square^{-1}x]$。

## 6. 收敛速度和不组装大矩阵的算法

将方壁外导纳与半径 $\ell$ 处零温的同心圆环比较。试温在圆外取零可知 $B$ 不超过圆环 Dirichlet 时的对角反射，零高度为 $d^{2j}$，非零高度为 $s_j(\nu)/s_j(\nu\ell)$。此处 $s_j(y)=I_j(y)/K_j(y)$，$d\log s_j/d\log y=W_j(y)\ge2j$。因此 $B\le d^2 I$。另一方面 $P_o\ge0$ 给出 $B\ge -P_e/P_i$ 的对角下界。$P_e=j+\nu K_{j-1}(\nu)/K_j(\nu)\le j+\nu$，由正项级数 $p\ge j$，又由 $y p'=j^2+y^2-p^2$ 与直线 $y-1$ 的首次交点比较得 $p\ge y-1$。当 $\nu\ge\pi$ 时 $P_e/p\le3$。从而

$$
-3I\le B'\le d^2 I .
$$

这里用到零高度块的下界原为 $-I$，剥离偶极后仍大于 $-2I$。记 $C=A_\beta^{1/2}B'A_\beta^{1/2},\,z=A_\beta^{1/2}e$，$\gamma=\beta(3-d^2)/2$。则

$$
g_{\rm ret}=\frac1{1+\gamma}\sum_{r\ge0}
\left\langle z,\left(\frac{C+\gamma I}{1+\gamma}\right)^r z\right\rangle,\qquad
\rho\le\frac{\beta(3+d^2)}{2+\beta(3-d^2)}<1 .
$$

截至 $N$ 次的绝对余量不超过 $\|z\|^2\rho^{N+1}/(1-\beta d^2)$。同一论证对未剥离的 $B$ 也成立，故 $1-f_0g_{\rm ret}>0$。反射矩实际只用 $A_\beta$ 与 $B'$ 的交替作用，无需计算平方根。角阶、高度阶正交投影强趋于恒等，有限截断的算子界相同。先在每个固定反射次数取极限，再用上述一致几何界控制余项，即得联合收敛。

还可直接得到整方胞谱隙。$S_\square\ge S-d^2UU^*\ge(1-d^2)S$，而 $S\ge (3P_s)^{-1}$。故 $L_\square$ 的谱上端不超过 $1-2(1-d^2)/3$。令 $\theta=(1-d^2)/3$，将 $L_\square$ 平移为 $L_\square+\theta I$，其能量范数不超过 $1-\theta$。这样只用[混合边界核](field.md)就有

$$
\sigma=\frac{2\beta}{1+\beta\theta}
\sum_{r\ge0}\left(\frac{\beta(L_\square^*+\theta I)}{1+\beta\theta}\right)^r g .
$$

这是本几何下包括 $\beta=1$ 的含参温度场级数。$\theta\downarrow0$ 时收敛变慢，反映极密条件。离线参考计算在单列用本章第 1 节的平移幂，在晶格上用正定 $I-C$ 的共轭梯度求积。等价于对同一标量测度的 Lanczos 连分式。假设模态运算精确，残差平方 $\|r\|^2$ 对应的标量误差在 $\|r\|^2/(1+3\beta)$ 与 $\|r\|^2/(1-\beta d^2)$ 之间。该结论没有计入子午求积和通道截断。离线会存储较多模态及其一维求积权，并迭代求值。在线式没有这些步骤。

## 7. 选取标量响应

直接截断 $K$ 在窄隙和高反差下变化很陡。定义

$$
F(t,d,\beta)=\frac{1-\beta m/g_{\rm ret}}{\beta}.
$$

将第 5 节的精确式改写，得到

$$
\boxed{\quad k_x=k_y=k_b\left(1+
\frac{2\beta f}{1-\beta(f+F)}\right).\quad}
$$

这里尚无近似。它允许在标量上处理全部反射，不强迫真实温度由几个基函数张成。把 $g_{\rm ret}=\beta m+\beta^2 g_2+O(\beta^3)$ 代入，比较 $K=1+\delta f-\delta^2 M_x+\ldots$ 得到

$$
g_2=\frac{f(1-f)-2M_x}{f_0}=\frac{M_z}{f_0},\qquad F(t,d,0)=\frac{M_z}{f}.
$$

其中 $M_x,M_z$ 采用全胞归一化，第二个等号使用 $2M_x+M_z=f(1-f)$。这解释了两个方向在弱反差二阶上的联系。另一种推导能解释其有理结构。令归一向量 $q=e_x\chi/\sqrt f$ 使用体积平均内积，$J_v=I-2B_{\rm vol}$，$B_{\rm vol}=PP^*$ 为[体谱算子](field.md)。把空间分成 $q$ 与正交补，$Q=I-qq^*$。记 $r=QJ_vq,\ T=QJ_vQ$ 限于补空间。对 $I-\beta J_v$ 的标量 Schur 补给出

$$
f+F=\langle q,J_vq\rangle+\beta\langle r,(I-\beta T)^{-1}r\rangle .
$$

因此 $F=F(0)+\beta\int_{-1}^1(1-\beta y)^{-1}d\zeta(y)$，$d\zeta$ 非负。$F$ 非减，$F(0)\ge0$。该表示支持用 Gauss 求积、Jacobi 连分式或 Padé 代替高阶反射。由于 $T$ 的谱可能跨过零，不能未经变换直接套用只针对正半轴 Stieltjes 变量的交错界。在接近密排且 $\beta$ 接近 1 时，有限极点没有精确闭合保证。

## 8. 常规区域的定义

选 $d_*=0.997$，$Z=1-(1-d_*^2)^{1/4}$。常规式的坐标为

$$
X=2t-1,\qquad Y=2\frac{1-(1-d^2)^{1/4}}{Z}-1,\qquad
W=1-2\sqrt{1-\beta}.
$$

这里只对 $F$ 投影。$Y$ 在 $d=0$ 自动为偶，第四次根对平方根尺度再作一次端点加密。$W$ 对小 $\lambda$ 加密。它们是计算坐标的选择，不能解读成真解的唯一奇性指数。运行时用 $1-\beta=2\lambda/(1+\lambda)$ 计算，不从两近数相减。

第一类 Chebyshev 多项式记 $T_j$。对参数轴 $\xi=X,Y,W$，分别用 $N=28,32,22$ 个点 $\xi_r=\cos[(r+1/2)\pi/N]$。每个点上的值由本页第 6 节的返回级数给出。单轴的变换矩阵是

$$
D_{jr}=\frac{2-\mathbf1_{j=0}}{N}\cos\frac{j(r+1/2)\pi}{N}.
$$

三个方向依次作用得到 $C_{ijk}$。每个系数都是有限和，输入只有几何与对比度节点。没有回归夹具参与求系数。

### 8.1. 端点条件的处理

$t\to0$ 时直柱半径夹逼给 $K(t,d)-K(0,d)=O_d(t^2)$，固定 $d<1$ 时在 $\beta=1$ 附近解析，故用 $X=-1,\ W=1$ 的零一阶导数作为有限多项式的精确约束。对 $\xi=\pm1$，$d_j=T'_j(\xi)=\xi^{j+1}j^2$。常数保留，去掉一次独立基，对每个 $j\ge2$ 取

$$
\varphi_j=
\frac{T_j-d_j\sum_{i<j}d_iT_i/\sum_{i<j}d_i^2}
{\sqrt{1+d_j^2/\sum_{i<j}d_i^2}}.
$$

$T_0$ 的导数为零。非恒定模式在 Chebyshev 权下等范数，新向量与所有更低的受约束多项式正交。[projection.py](../../../tools/green/projection.py) 在 $X,W$ 两轴按上式正交变换，$Y$ 不变，保留 $i+j+k\le N_p$，再变回标准基和幂基。生产实现取 $N_p=16$，即 X16。两个受约束轴的最高阶均不超过各自产生节点数减一。

### 8.2. 在线公式和系数索引

$$
F_{N_p}=\sum_{i+j+k\le N_p}a_{ijk}X^iY^jW^k,\qquad
\boxed{K_{N_p}=1+\frac{2\beta f}{1-\beta(f+F_{N_p})}.}
$$

[系数表](../../../src/solder/green/coefficients.rs)的 `P16` 依 $i$ 从高到低存储。固定 $i$ 时，按 $s=j+k$ 递增，再按 $j=0,\ldots,s$，取 $k=s-j$。每个 $i$ 块末尾补零至 4 的倍数。X16 有 937 个非零系数，计入零项和补位后共 996 个数。极密分支另用 $6\times26\times26=4056$ 项。

[lateral.rs](../../../src/solder/green/lateral.rs) 先沿 $X$ 降幂递推，令 $b_{jk}=\sum_i a_{ijk}X^i$。每个 $b_{jk}$ 的偏移为 $s(s+1)/2+j$。再按 $s=16,\ldots,0$ 对 $0\le j\le s$ 同时递推 $p_j\leftarrow W p_j+b_{j,s-j}$，初值为零，最后沿 $Y$ 对 $p_j$ 做一次 Horner 递推。这样不需要单独存放 $Y$ 和 $W$ 的各次幂。

常规式在 $\beta=0$ 精确返回 $k_b$，并保留一阶弱反差和稀疏尺度。二阶材料系数和稀疏首项系数由投影近似。设近似误差为 $e_F$，原分母 $D=1-\beta(f+F)$，则

$$
\frac{\widehat K-K}{K}=
\frac{2\beta^2 f\,e_F}{(D-\beta e_F)(D+2\beta f)}.
$$

这说明为什么窄隙下对 $F$ 很小的误差仍需单独处理。固定离散节点得到的是一个确定的近似。先令离线求和与节点数增加，再提高总次数，端点约束空间对连续函数稠密。以正交权平方平均计，投影收敛。理由是轴端导数的任何有限偏差都可用随次数增大的单个 $T_j/j^2$ 以任意小的一致范数消去，张量积与总次序空间穷尽其并。这里没有用正交收敛推断有限阶一致误差或正定性。

## 9. 离线单列系数

第 $j$ 个角阶的测试函数 $U_n=H_{nj}/\sqrt{W_{nj}}$。反射矩

$$
M^{(r,j)}_{n n'}=[P_s U_n,D_L^r U_{n'}],\qquad
(A_\beta)_{n n'}=\tfrac32\sum_{r\ge0} v^{r+1}M^{(r,j)}_{n n'}
$$

只需子午线上一维积式求积。$P_s U_n$ 从 $r\partial_r+z\partial_z$ 直接求导，$n=0$ 则为 $j U_0$。令镜像源高度为 $2at+\epsilon z'$，$a\in\mathbb Z,\ \epsilon=\pm1$。顶底绝热时两个镜像同号。记 $D$ 为该源到观测点的距离，第 $j$ 阶核为

$$
\frac1{4\pi}\int_0^{2\pi}\cos(j\theta)
\left[\frac1D+\frac{4at(z-at)}{D^3}\right]\,d\theta .
$$

这是 $L$ 的源法向核，与观测法向核互为伴随。角积分以环谐函数递推。设 $h$ 是两子午点的距离、$P=rr'$、$V=h^2+4P$、$\xi=1+h^2/(2P)$，令 $N_j$ 为 $1/D$ 的角积分含 $1/(4\pi)$ 系数，

$$
\begin{aligned}
N_0&=\mathbf K(4P/V)/(\pi\sqrt V),&
N_1&=\xi N_0-\sqrt V\,\mathbf E(4P/V)/(2\pi P),\\
(j+1/2)N_{j+1}&=2j\xi N_j-(j-1/2)N_{j-1},&
D_j&=\frac{(j-1/2)(N_{j-1}-\xi N_j)}{h^2(1+h^2/(4P))}.
\end{aligned}
$$

$\mathbf K,\mathbf E$ 采用参数而非模数，$D_j$ 对应 $D^{-3}$。分离时用衰减解的后向比值递推。子午坐标 $z=t(1-\xi_0^2)$，邻面片对观测点两侧作幂映射，再积局部基函数。对 $|a|>J$ 的像，按轴向球谐展开并对 $a$ 求和。用 $P_i^j$ 表示伴随 Legendre 函数，该尾核是

$$
-4\sum_{\substack{i,h\ge j\\i-j,\ h-j\ {\rm even}}}
\frac{h(i+h)!\,\zeta(i+h+1,J+1)}{(2t)^{i+h+1}}\,
\frac{P_i^j(z)P_h^j(z')}{(i+j)!(h+j)!}.
$$

来自成对像的偶延拓和源法向微分。取 $J=\lceil2.8/t\rceil$ 时球心距大于两母球半径和，级数绝对收敛。默认离线常规表截到 $i+h\le34$，单列累加 34 个平移幂。横向高度和角阶预算见 [lateral.py](../../../tools/green/lateral.py)，按 $\operatorname{arcosh}(1/d)$ 的倒数加密。它们是截断预算，实际误差通过独立提高多项预算计算。

## 10. 极密参考面的高角阶近似

为加速极密数据，完整球的自由空间散射可直接展开为实球谐。由 $I_j$ 的幂级数，将 $\cos(\nu z)I_j(\nu r)$ 的齐次调和项与 $P_h^j$ 比较，再以 $\int_{-1}^1(P_h^j)^2 dz=2(h+j)!/[(2h+1)(h-j)!]$ 归一。对 $h=j,j+2,\ldots$，取公共相位后

$$
\begin{aligned}
V_{hn}&=\frac{\sqrt2\,\nu^h}
{I_j(\nu)\sqrt{W_{nj}\,t\,(h+j)!(h-j)!}}\quad(n>0),\\
V_{h0}&=\mathbf1_{h=j}\,\frac{2^j j!}{\sqrt{2j(2j)!\,t}},\\
A_{\rm ball}&=V^\top\operatorname{diag}\!\left(\frac{\beta h}{h+(1-\beta)/2}\right)V .
\end{aligned}
$$

最后一行来自完整球内外导纳 $h$ 与 $h+1$。每个 $h$ 的公共相位在二次型中抵消。该式仅对自由空间完整球精确。窄隙制表中，当角阶索引 $r\ge\lceil 8/t^2\rceil$、$j=2r+1$ 时用它替代计算代价较高的截带矩。比较表把阈值升至 $\lceil11/t^2\rceil$，低层高时通常完全没有切换。此处的误差属于离线数值误差，未将完整球替代理解为截球的严格恒等式。

## 11. 近似边界

常规区只在 $\sqrt{1-d^2}/d\ge0.08$ 使用纯 X16。$d\ge0.997$ 转入[窄隙支路](narrow.md)，两界之间按间隙平滑衔接。坐标 $Y$ 的归一尺度由 $0.997$ 给定，因而过渡带内仍在投影区间内。上面的单列、方阵收敛界针对完整算子，不能用作 16 次截断、离线积分或窄隙外推的误差上界。

从未截断的场可另行检查几何单调性。固定 $d$，令 $\zeta=z/t$，焊料截面随 $t$ 增大而缩小，能量中 $|T_\zeta|^2$ 的系数也降低，所以 $K$ 随 $t$ 不增。固定 $t$，先增加加载方向的半宽，将旧扰动零延拓，超额能量不变而体积增加。再增大另一半宽 $L_y$，改用 $y/L_y$ 坐标，材料系数与横向导数权重都不增。两步合起来给出 $K$ 随 $d$ 非降。
