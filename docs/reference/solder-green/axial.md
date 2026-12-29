# 厚向 G4 的完整推导

[Green 方法](../solder-green.md) · [混合边界与温度场](field.md) · [接触内解](contact.md) · [制表](projection.md) · [Rust 求值](../../../src/solder/green/axial.rs)

本页 $K=k_z/k_b=1+\delta f_0 Z$，$M_j=M_{z,j}$，$d\mu=d\mu_z$。$G_*$ 表示贯通形状因子，$\mathcal G$ 表示 Green 核。第 1 至 5 节采用完整算子，第 6 节起给出 G4 的有限近似。

## 1. 分相调和、跳跃关系与温度

只取 $0<z<t$，$r(z)=\sqrt{1-z^2}$，$dS=d\varphi\,dz$，$\Gamma_+$ 为这段球面。记 $[a,b]=(\pi t)^{-1}\int_{\Gamma_+}a b\,dS,\ g=n_z=z$。$\Gamma_+$ 上的扰动迹取为两端零迹函数的迹，配对在必要时按对偶理解。球面法向 $n$ 从焊料指向基体。设 $P_s,P_b$ 分别为两相的外法向 Dirichlet-to-Neumann 映射，端面和中面齐次 Dirichlet，侧面齐次 Neumann。基体在球面的外法向为 $-n$。两者由各自的最小调和延拓能量定义，正、自伴。令 $w=-u|_{\Gamma_+}$，由通量平衡

$$
(\kappa P_s+P_b) w=\delta g,\qquad Z=m-[g,w].
$$

$S=(P_s+P_b)^{-1}$ 为单层势的迹，取半胞 Green 核 $\mathcal G_+$。可由全胞核对源点 $z$ 取奇部之差得到，归一化为作用在半胞源上的核。$S$ 本身的积分用 $dS$。令 $K_\Gamma$ 为核 $\partial_{n_y}\mathcal G_+(x,y)$ 的主值双层算子。Green 表示与从焊料一侧取迹给出

$$
S P_s=\tfrac12 I+K_\Gamma,\qquad
L=I-2S P_s=-2K_\Gamma,\quad F=Sg,\quad
w=2\beta (I-\beta L)^{-1} F .
$$

符号可由孤立完整单位球的自由空间核检验，$K_\Gamma$ 在 $l$ 次球谐上为 $-1/[2(2l+1)]$。对接触线先在开曲面取迹，在能量空间延拓。也可将扰动跨两定温面奇延拓，此时周期球带在圆周相接，$t<1$ 时局部为 Lipschitz 折面，无须另加未知的圆盘密度。

温度场的单层表达是

$$
T(x)=z-\int_{\Gamma_+}\mathcal G_+(x,y)\sigma(y)\,dS_y,\qquad
\sigma=(P_s+P_b)w=\delta(g-P_s w)=2\beta (I-\beta L^*)^{-1}g ,
$$

其中星号是表面配对的伴随。另一种表达是在两相分别把 $w$ 调和延拓后从 $z$ 中减去。半胞以外作奇延拓。法向连续的是 $k\partial_n T$，沿 $n$ 的温度导数满足 $\partial_n T_b-\partial_n T_s=\sigma$。$L$ 在 $\langle h_1,h_2\rangle_{S^{-1}}=[h_1,S^{-1}h_2]$ 下自伴，谱落在 $[-1,1]$，因为 $0\le P_s\le S^{-1}$。故任意有限反差都有

$$
\boxed{Z=m-2\beta\sum_{j=0}^\infty \beta^j [g,L^j F] }.
$$

这是第一种纯界面精确级数。它与体级数是同一谱问题，$[g,L^j F]=\int (1-2s)^j d\mu(s)$。例如零次为 $M_0$，一次为 $M_0-2M_1$。以下分离侧壁，令高反差下的计算更经济。

## 2. 去掉横向壁的辅助问题与 Kelvin 不等式

下标 0 指横向无限、上下定温的单列辅助问题，其远场扰动衰减。只改变基体的外边界。取 $S_0,L_0,F_0$。有限能量的单列外域调和延拓 $v$ 在 $z=0,t$ 为零。把它向无限半空间其余部分零延拓，再作三维 Kelvin 反演

$$
v^\#(x)=|x|^{-1}v(x/|x|^2).
$$

在焊料内这是界面迹 $h$ 的可行延拓。$z=t$ 盘反演到 $z\ge t$，中面不变。对单位球外的函数直接变量代换，径向交叉项为 $\partial_r(r v^2)$，所以

$$
\int_{\Omega_s^+}|\nabla v^\#|^2
=\int_{\Omega_{b,0}^+}|\nabla v|^2-\int_{\Gamma_+}h^2\,dS .
$$

由内部调和延拓最小性得到 $P_{b,0}\ge P_s+I$（半径为 1）。于是 $L_0\ge0$。反方向用 [径向延拓](field.md) 将内部函数送到有限宽外环，得 $P_{b,0}\le C(t)P_s$，$C(t)<\infty$。故 $0\le L_0\le q_* I$，$q_*=(C(t)-1)/(C(t)+1)<1$，在 $S_0^{-1}$ 度量下理解。此结论对所有方位次成立。侧壁改为有限绝热方壁会降低基体最小能量，不能把单列的非负谱直接当成整个方阵的定理。

定义

$$
R_\beta=(I-\beta L_0)^{-1},\quad a_j=[g,L_0^j F_0],\qquad
Z_0=m-2\beta\sum_{j\ge0}a_j\beta^j,\qquad
\boxed{G_*=m-2\sum_{j\ge0}a_j}.
$$

第二式可在 $\beta=1$ 求和，因为固定几何的谱隙为正。这也是 $2R_1 F_0=P_s^{-1}g$ 的直接结果。$a_j\ge0$，$a_{j+1}\le q_*a_j$，$a_j^2\le a_{j-1}a_{j+1}$。固定 $N$ 项的余量不超过 $2\beta^{N+1}a_N/(1-\beta q_*)$。实际观察到的末项比值是尾谱上端的下估计，不能把它代入上界冒充证明。若只需有限反差，也可用 $q_*=1$ 作保守界。

令 $x=1-2s$，把单列的 $d\nu|_{s>0}$ 推送为 $d\omega(x)$，则

$$
\boxed{Z_0=G_*+(1-\beta)\int_{[0,q_*]}\frac{d\omega(x)}{1-\beta x}},\quad
\int x^j d\omega=2\sum_{i\ge j}a_i,\quad \int d\omega=m-G_* .
$$

这里的 $a_i$ 来自 Green 核反复作用，与材料、节距和 FEM 均无关。因此可以离线计算几何系数并做低阶正权求积。$Z_0$ 是归一化的单列超额导热响应，只有再加邻列作用才是方阵。

## 3. 单列的三种展开

**高度 Fourier–Bessel**。令 $\nu_n=n\pi/t$，$x_\perp$ 为横向位置。二维修正 Helmholtz 基本解为 $K_0(\nu |x_\perp-y_\perp|)/(2\pi)$，其中 $I_j,K_j$ 是修正 Bessel 函数。故

$$
\mathcal G_{+,0}(x,y)=\frac{1}{\pi t}\sum_{n\ge1}
 \sin(\nu_n z)\sin(\nu_n z')K_0(\nu_n|x_\perp-y_\perp|).
$$

圆周卷积把 $K_0$ 变成 $I_j(\nu_n r_<)K_j(\nu_n r_>)$。$a_0$ 的单列式是

$$
a_0=\frac4{t^2}\sum_{n\ge1}\int_0^t\int_0^t zz'\sin(\nu_n z)\sin(\nu_n z')
 I_0(\nu_n r_<)K_0(\nu_n r_>)\,dz\,dz'.
$$

该式与项目现有的[弱反差矩推导](../solder-moments.md)相同。邻列可精确单独求和，见第 4 节。

**球谐与镜像**。对轴向源 $z'=\pm y,\ 0<y<t$ 分别取正负号，平移 $2kt\mathbf e_z$，$k\in\mathbb Z$。每个镜像都以其球心为基点。对观测向量 $X=x-2kt\mathbf e_z$，源单位向量 $Y$，$d'=|X-Y|$，

$$
-2\partial_{n_Y}(1/d')=\frac1{d'}+\frac{1-|X|^2}{d'^3},
\qquad 1-|X|^2=4kt(z-kt).
$$

本球 $k=0$ 时第二项恰好消失。外球 $|X|>1$ 在开带内严格成立，即使完整母球相交。用 $P_j$ 的生成函数

$$
\frac1{|X-Y|}=\sum_{j\ge0}\frac{P_j(\widehat X\cdot Y)}{|X|^{j+1}}
$$

得到镜像的 $L_0$ 项为各阶单层乘 $-2j$。本球按对称迹或 Abel 极限取值，本球 $L_0$ 核与单层相同。球谐加法定理把各阶分离成 $P_j^h(z')P_j^h(X_z/|X|)$ 与角向因子，$h=0,4,\ldots$。偶 $h$ 下 $P_j^h(z')$ 是多项式。$g=z'$ 的投影、两多项式的球带内积都可以用 $\int_0^t z^n dz=t^{n+1}/(n+1)$ 完成。**开带截断破坏了整球正交性**，这正是只保留偶极不能闭合的原因之一。

对于远轴向镜像 $|k|>J,\ t(J+1)>1$，还有更快的解析尾项。记 $p_j=P_j^h/(j+h)!$，按 $h$ 次圆周谐波作用在正半带，单层环核（已对源角积分，尚未对 $y$ 积分）为

$$
N_h^{\rm far}(z,y)=-2\sum_{\substack{i,j\ge h+1\\ i,j\ {\rm odd}}}
\frac{(i+j)!\,\zeta(i+j+1,J+1)}{(2t)^{i+j+1}}p_i(z)p_j(y).
$$

$L_0$ 仍只需将源阶乘 $-2j$。推法是对 $2kt>2$ 写 $1/d'=\int_0^\infty e^{-u(2kt+y-z)}J_0(u|x_\perp-Y_\perp|)\,du$，取第 $h$ 个角谐波，再展开 $e^{uz}J_h(ur)=(-1)^h\sum_{i\ge h}p_i(z)u^i$。源的负指数给 $(-1)^j$，关于中面取奇差及正负镜像相加只剩双奇阶，径向积分给阶乘，剩余镜像求和给 Hurwitz zeta。展开在所选远区绝对收敛。这里 $J_h$ 是普通 Bessel 函数。

**近区环核**。写 $r'=r(y)$，$h_2=(r-r')^2+(z-2kt\mp y)^2$，$B=h_2+4rr'$，定义
$$
(N_h,D_h)=\frac{1}{4\pi}\int_0^{2\pi}\cos(h\varphi)(d'^{-1},d'^{-3})\,d\varphi .
$$
则 $S_0,L_0$ 的每个镜像分别使用 $N_h,N_h+4kt(z-kt)D_h$，并乘源的奇反射号。用参数形式的完全椭圆积分

$$
N_0=\frac{\mathbf K(1-h_2/B)}{\pi\sqrt B},\qquad
D_0=\frac{\mathbf E(1-h_2/B)}{\pi\sqrt B\,h_2}.
$$

令 $X=1+h_2/(2rr')$，有 $N_1=XN_0-Bh_2D_0/(2rr')$，
$(j+1/2)N_{j+1}=2j XN_j-(j-1/2)N_{j-1}$，
$D_{j+1}=XD_j-(j+1/2)N_j/(rr')$。后两式由角向分部积分得到。远离奇点正向递推会放大舍入误差，改用 $q=\exp(-\operatorname{acosh}X)$，对 $\alpha=1/2,3/2$ 分别取

$$
\frac12\left(\frac{q}{rr'}\right)^\alpha\frac{(\alpha)_h q^h}{h!}
\,{}_2F_1(\alpha,\alpha+h;h+1;q^2).
$$

这是 $(1-q e^{i\varphi})^{-\alpha}$ 与共轭因子的二项级数卷积。本球对角只有可积对数奇点。代码 [axial.py](../../../tools/green/axial.py) 按 $z=t(1-x^4)$ 分段，近区对 Lagrange 基函数作积式求积，同段在观测点分开，邻段向最近端聚点。该程序是离线反射矩积分器。它缓存一维积分权，存储量随节点数平方增加，不对这些权构成的离散算子做分解、求逆或特征值求解。实际积分精度由加密与互易检查衡量，未给出区间算术证书。

## 4. 正方阵的精确传播项

横向按 $2\ell$ 周期复制。对于四重对称子空间，这一延拓在原胞四壁具有零法向导数。横向格矢 $\mathbf a=2\ell(u,v),\ (u,v)\in\mathbb Z^2\setminus\{(0,0)\}$，其极角记作 $\theta_a$。层高 Dirichlet 谱没有零模，故每个非本列项对格距指数衰减。设 $E_0=1,\ E_j=\sqrt2\cos(j\varphi)$（$j=4,8,\ldots$），$b_0=1,\ b_j=\sqrt2$（$j>0$）。使用单位圆柱上按 $[\ ,\ ]$ 归一的调和函数

$$
H_{nj}=\frac{I_j(\nu_n r)}{I_j(\nu_n)}\sin(\nu_n z)E_j,\qquad
B_{nj}=P_s H_{nj}=\partial_n H_{nj}|_{\Gamma_+}.
$$

显式求导只要把径向高度部分换成 $\nu_n[r I_j'(\nu_n r)\sin(\nu_n z)+z I_j(\nu_n r)\cos(\nu_n z)]/I_j(\nu_n)$。$H$ 既表示迹的合成，也用 $H^*v=([H_{nj},v])$ 表示分析。$B_{nj}$ 仅在本节用作法向迹，不同于体极化算子。

对两个横向圆分别用 Graf 加法定理，在 $e^{ip\varphi_x+iq\varphi_y}$ 基下平移因子是 $(-1)^q e^{-i(p+q)\theta_a}K_{p+q}(\nu_n|\mathbf a|)$。合并正负角阶并按镜面对称消元，得到

$$
\begin{aligned}
\mathcal T_h(\nu)&=\sum_{\mathbf a\ne0}K_h(\nu|\mathbf a|)\cos(h\theta_a),\\
C_{nj,n'k}&=\mathbf1_{n=n'} I_j(\nu_n)I_k(\nu_n)\frac{b_j b_k}{2}
\left(\mathcal T_{j+k}(\nu_n)+\mathcal T_{|j-k|}(\nu_n)\right),\\
S&=S_0+H C H^* .
\end{aligned}
$$

核的 $1/(\pi t)$ 正好进入配对。$j=k=0$ 时 $C_{n0,n0}=I_0(\nu_n)^2\mathcal T_0(\nu_n)$。因此第一个弱反差矩可写成

$$
M_0=a_0+\sum_{n\ge1}\mathcal T_0(\nu_n)
\left(\frac2t\int_0^t z\,I_0(\nu_n\sqrt{1-z^2})\sin(\nu_n z)\,dz\right)^2 .
$$

令 $q_{nj}=[g,R_\beta H_{nj}]$、$X_{nj,n'k}=[B_{nj},R_\beta H_{n'k}]$。由于单列的连续旋转对称性，$q_{nj}=0$ 除非 $j=0$，$X$ 只耦合同一角阶下的不同高度阶。$P_sR_\beta$ 和 $R_\beta S_0$ 自伴，所以 $X=X^\top$。将 $w_0=2\beta R_\beta F_0$ 代回

$$
w=w_0+2\beta R_\beta H C y,\qquad y=H^*(g-P_s w).
$$

由 $I-2\beta P_s R_\beta S_0=(1-\beta)R_\beta^*$，

$$
(I+2\beta X C)y=(1-\beta)q .
$$

最终得到方胞分离公式

$$
\boxed{\begin{aligned}
Z&= Z_0-2\beta(1-\beta)\,\mathcal P,\\
\mathcal P&=q^\top C(I+2\beta X C)^{-1}q .
\end{aligned}}
$$

$Z_0,q,X$ 只依赖 $t,\beta$，$C$ 只依赖 $t,d$。主项和每个往返传播项都可以用一维环核反射矩定义。$Z-Z_0$ 在弱反差为一阶，在高反差趋于零，但 $K-(1+\delta f_0 Z_0)$ 在高反差一般趋于非零常数。$j=4,8,\ldots$ 在第一次传播时不能直接贡献，至少要通过一次 $X$ 和两次 $C$ 回到 $j=0$，故对 $K$ 最早出现在三阶反差项中。截掉它们是可比较的近似，绝非边界条件给出的轴对称性。

## 5. 为什么方阵项也能无矩阵求逆地收敛

用半径 1 的虚拟圆柱将横向传播与内部几何分开。圆柱面归一化仍为 $(\pi t)^{-1}$。对于每个 $(n,j)$ 令

$$
P_i=\nu_n I'_j(\nu_n)/I_j(\nu_n),\quad
P_e=-\nu_n K'_j(\nu_n)/K_j(\nu_n),\quad W=P_i+P_e=1/(I_jK_j).
$$

最后一步用了 Wronskian 恒等式。辅助圆柱在无限板内的单层迹为 $W^{-1}$，在方胞内为 $W^{-1}+C$。给定圆柱上的迹，截掉方壁以外的外域并放开壁上取值，只会降低最小外域能量，且外域能量非负。故按二次型序

$$
0\le C\le P_i^{-1}-W^{-1},\qquad
0\le W^{1/2} C W^{1/2}\le P_e/P_i.
$$

另一方面 $2\beta X=H^*(\delta^{-1}P_s^{-1}+S_0)^{-1}H\le H^* S_0^{-1}H\le W$。后一不等式来自给定球面迹的可行延拓，即在单位圆柱内用 $H$，外部接衰减的 $K_j$。于是 $\mathcal P\ge0$，且有限截断与无穷算子在适当的 $W$ 加权空间下都受控。取 $w=\sqrt{\nu_n^2+j^2}$。圆柱外域用 $\exp[-w(r-1)]$ 作试函数，得 $P_e\le w+1/2$。$p(x)=x I'_j(x)/I_j(x)$ 满足 $xp'=x^2+j^2-p^2$。与 $\sqrt{x^2+j^2}-1$ 比较，在可能相交且右端非负处，$xp'=2\sqrt{x^2+j^2}-1\ge x^2/\sqrt{x^2+j^2}$，再用原点起值可得 $P_i\ge w-1$。因此可取通用常数

$$
\eta=\frac{\pi+1/2}{\pi-1},\qquad 0\le D=C^{1/2}(2\beta X)C^{1/2}\le \eta I .
$$

以上可先对有限支撑的圆柱迹、有限模态投影证明，然后引入 $\widetilde C=W^{1/2}CW^{1/2},\ \widetilde X=W^{-1/2}(2\beta X)W^{-1/2},\ \widetilde q=W^{-1/2}q$，在有界算子上取极限。$\widetilde q$ 平方可和来自 $H^*S_0^{-1}H\le W$ 与 $R_\beta$ 在能量空间有界。下文 $C^{1/2}$ 也可理解为在这组缩放坐标中取正平方根。用 $v=C^{1/2}q,\ h=\eta/2$ 得

$$
\mathcal P=\langle v,(I+D)^{-1}v\rangle
=\frac{1}{1+h}\sum_{j=0}^\infty\left\langle v,
\left(\frac{hI-D}{1+h}\right)^j v\right\rangle .
$$

前 $N$ 项误差至多 $(q^\top C q)(h/(1+h))^N$，公比小于 0.461。计算中第 $j$ 次只要左右分配 $C$ 并递推向量，不求平方根或矩阵逆。有限高度及角向投影随阶数趋于无穷时，缩放后的有界算子强收敛，多项式作用收敛，余项又有统一界。对固定有限模态，格点和由 $K_j$ 的指数衰减绝对收敛。由此得到有明确取极限顺序的第二种精确级数。上述公比只管传播次数，不能当成截断高度、角阶、格点或积分的误差。

首两矩 $p_0=q^\top C q,\ p_1=2\beta(Cq)^\top X(Cq)$ 已给

$$
\frac{p_0^2}{p_0+p_1}\le\mathcal P\le p_0-\frac{p_1}{1+\eta}
$$

（$p_0=0$ 时取零）。同样可用正谱矩 Gauss 和 Radau 逼近。若只保留一个高度、一个角阶，公式化为 $q_{10}^2 C_{10,10}/(1+2\beta X_{10,10}C_{10,10})$。一维消元对所保留的通道精确，对原问题仍有模式截断误差。

## 6. G4 的主公式与单列项

$$
t=H/D,\quad d=D/p,\quad c=\sqrt{(1-t)(1+t)},\quad m=1-t^2/3,\quad f_0=\pi d^2/4,
\quad \lambda=k_b/k_s,\quad\beta=\frac{1-\lambda}{1+\lambda},\quad r_\beta=\frac{2\lambda}{1+\lambda}=1-\beta.
$$

令 $u=t/(1+c),\ v=1-\sqrt{1-u},\ y=\lambda^{1/4},\ w=1-\sqrt{r_\beta}$。$u=\tan(\arcsin(t)/2)$ 使 $t=2u/(1+u^2)$，$c=(1-u^2)/(1+u^2)$。$v$ 在接触端加密。在常规接触区取

$$
\boxed{k_z=k_b+(k_s-k_b)f_0 Z},\qquad
\boxed{ Z=G+r_\beta\big[B-2\beta t^3 P\big]. }
$$

若 $k_s=k_b$ 直接返回 $k_b$。第二式中 $G$ 为 $G_*$ 的有限表达，$P=\mathcal P/t^3$。$B$ 表示 $Z_0$ 分出 $G$ 后的余项除以 $r_\beta$。先除后乘的推导用于识别系数，实际表达式在 $r_\beta\downarrow0$ 时也可稳定求值。

### 6.1. 贯通项

记 $a_j=[g,L_0^jF_0]$，以 $\mathcal A(u)$ 表示下式中 $A$ 的有限展开。
$$
A=\frac{c}{t^3}\frac{2\sum a_j}{m-2\sum a_j}+\frac{mc}{4}\ln c,\quad
k=t^3\left(\mathcal A(u)-\frac{mc}{4}\ln c\right),\qquad
G=\frac{mc}{c+k},\quad r=\frac{mk}{c+k}.
$$
$r$ 直接与 $G$ 分开计算，避免 $m-G$ 的薄层相消。$\mathcal A$ 分出 $G_*^{-1}$ 的首个小盘对数以改善可展开性。强制 $\mathcal A(0)=4\zeta(3)/\pi^3$ 与 $\mathcal A(1)=\pi/6$，分别由条带解和半空间圆盘解给出。方法是对截断多项式加唯一的端点残差一次插值。

### 6.2. G4 的单列式

从 $D_j=2\sum_{i\ge j}a_i$ 有 $D_0=m-G_*$。按[接触区局部分析](contact.md)取
$$
U=\frac{c}{c+\pi\lambda},\qquad
\mathcal H=-\log(\lambda+c/\pi)+U^2\mathcal J_2(U),\qquad
F(v,y)=\frac1{t^4}\sum_{j\ge1}D_j\beta^{j-1}-2\mathcal H .
$$
$\mathcal J_2$ 是 $J(U)/U^2$ 的逼近，大 $s$ 端 $J_2(0)=\pi^2/24-1/2$。$t^4$ 来自 $a_0=O(t^3), L_0$ 在薄层边界层首个修正为一阶，$D_1=O(t^4)$。用投影 $\mathcal F$ 代替 $F$，
$$
\boxed{B=r+\beta t^4[2\mathcal H+\mathcal F(v,y)].}
$$
未截断时 $Z_0=G_*+r_\beta\sum_{j\ge0}D_j\beta^j$。分出 $j=0$，余项提取 $\beta t^4$ 即得上式，减去再加回的 $\mathcal H$ 恒等消去。有限投影借此减弱接触端的快速变化。两个尺度见[接触内解](contact.md)和[薄层阶数](spectrum.md)。

## 7. 四通道邻列项的显式消元

按第 4 节的 $q,X,C$，令 $s_{nj}=\sqrt{2\pi\nu_n}e^{-\nu_n}I_j(\nu_n)$，
$$
Q_n=s_{n0}q_{n0}/t,\qquad
Y^{(j)}_{nm}=t s_{nj}s_{mj}X_{nj,mj}.
$$
这是把指数增长从柱谐波移至衰减的晶格项的精确换元。尺度 $1/t$ 和 $t$ 分别消去薄层下源项及法向导数的主阶。对 $\xi=td/n,\ z=2\pi/\xi$ 定义
$$
\mathcal S_h(\xi)=\sqrt{2z/\pi}\sum_{(i,k)\ne0}e^z K_h(z\sqrt{i^2+k^2})\cos(h\arg(i+\mathrm{i}k)).
$$
上式极角是整数对 $(i,k)$ 的极角，即 $\operatorname{atan2}(k,i)$。实际以缩放的 $e^x K_h(x)$ 求值。对 $n=1,2$，
$$
a_n=\frac{\sqrt{td}}{4\pi^2 n^{3/2}}\exp[-2n\pi(1/d-1)/t],\qquad
(A_n,E_n,D_n)=a_n(\mathcal S_0,\sqrt2\mathcal S_4,\mathcal S_0+\mathcal S_8)(td/n).
$$
本节的 $a_n,D_n$ 表示平移因子，与单列矩无关。令 $A,E,D$ 为以这些数为对角元的二阶对角阵，$B_j=2\beta Y^{(j)}$。对两个对称二阶阵，在 $I+AB$ 可逆时有标量恒等式
$$
\mathcal R(A,B)=(I+AB)^{-1}A=
\frac{A+\det(A)\operatorname{adj}B}{1+\operatorname{tr}(AB)+\det(A)\det(B)} .
$$
先消去角阶 4 的两项，再消去角阶 0 的两项，
$$
\boxed{A'=A-E\mathcal R(B_4,D)E,\qquad P_{\rm G4}=Q^\top\mathcal R(A',B_0)Q.}
$$
每个对称阵仅以三个标量存储，未装配四阶矩阵。

具体地，按角阶重排为两组高度向量。把缩放后的晶格阵和内部阵写成

$$
C'=\begin{pmatrix}A&E\\E&D\end{pmatrix},\qquad
B'=\operatorname{diag}(B_0,B_4).
$$

解 $(I+C'B')v=C'(Q,0)^\top$。第二行给 $v_4=(I+D B_4)^{-1}E(Q-B_0v_0)$，代入第一行即 $v_0=A'(Q-B_0v_0)$。因此只需 $Q^\top v_0$。当 $2\pi(1-d)/(td)>40$ 时略去邻列项，首个传播指数小于 $4.25\times10^{-18}$。这是数值截断，未给整个余量乘上相同的上界。

## 8. 极小接触圆的端点处理

在很小的 $c$ 和固定正 $\lambda$ 下，直接在 $\sqrt c$ 上截断多项式可能造成极小的几何单调性反转。将主式写成 $Z=r_\beta m+\beta W$，于是
$$
W=G+r_\beta\{t^4[2\mathcal H+\mathcal F]-2t^3P\}.
$$
取 $c_e=\min(1/N^2,\lambda/\pi)$，$N=20$ 是余项高度阶数。$1/N^2$ 是端部多项式节点的尺度，$\lambda/\pi$ 令 $\lambda/c$ 落入大参数区。这里是分辨率选择，未用 FEM 调参。$c<c_e$ 时仅对 $W$ 在 0 和 $c_e$ 间按下式作一阶插值。
$$
W(c)=W(0)+\frac{J_c}{J_{c_e}}[W(c_e)-W(0)],\qquad
J_c=4b I(\lambda/b),\quad b=\pi G(c)/4 .
$$
$b\sim c$ 且 $J_c|_{\lambda=0}=G(c)$。本小节将 $G$ 视为 $c$ 的函数。$I$ 的积分式逐点为正且随参数递减，$I(s)\sim1/(24s)$ 使 $J_c\sim c^2/(6\lambda)$。这同时保留弱反差一阶项 $m$，避免在有限反差点接触端产生错误的半整数低次项。$W(0)$ 按 $c=0,\ t=1,\ G=0,\ \mathcal H=-\log\lambda$ 求值。这是局部插值，未证明全局导数误差或断点处高阶光滑性。以 $U=b/(b+\pi\lambda)$ 计算时
$$
J_c=G U\left[\frac{U+(1-U)\log(1-U)}{U^2}+(1-U)\mathcal J_2(U)\right].
$$
第一项在很小 $U$ 时用 $\sum_{j\ge0}U^j/[(j+1)(j+2)]$ 的前七项。

## 9. 哪些性质能保留

在常规式中 $G+r=m$，$\beta=0$ 时 $Z=m$。端点分支把 $r_\beta m$ 保留在插值外，也保持弱反差一阶系数。固定几何、$\beta\uparrow1$ 时 $Z\to G$，$G$ 逼近真实 $G_*$。$t\downarrow0$ 时 $G\to1$，其余项趋零。$d\to0$ 时邻列项指数衰减，$f_0\to0$。有限反差时仍有焊料与基体间的法向热流。

$G$、接触余项、内部响应和晶格传播均有各自的截断。两个二阶块的消元在给定系数上是代数恒等式。保留两个高度和两个角阶不具有完整算子的全部谱性质。尤其是薄层与密排同时发生时，方阵高角阶会参与边界层修正。能量不等式、有限阶回归和网格加密分别见[场与标量](field.md)、[能量区间](bounds.md)和[方法比较](../solder-reduction.md)。
