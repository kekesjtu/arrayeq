# 截球焊点的 Green 函数法

[输入说明](../arrayeq使用说明/cli-interface.md) · [精度和耗时](solder-reduction.md) · [Rust 实现](../../src/solder/green.rs) · [重建系数](../../tools/green/README.md)

`green` 是给出真实节距的满方阵 C4、BGA 的默认方法，面内采用 X16，厚向采用 G4。要求 $0<H<D<p$、$k_s\ge k_b>0$。省略 `method`、指定 `"method": "auto"` 或显式选择 `"method": "green"` 等价。Rust 调用方可使用 `Method::Auto` 或 `Method::Green`。`green` 与其他方法共用密度及质量比热计算，不接受 `fem` 选项。

**精确结果是两方向各自的收敛级数。生产实现取有限阶投影，并在极密和极小接触圆区间延拓。** 运行时不做积分、迭代或通用线性方程求解。离线制表使用一维求积、特殊函数、模态求和及标量迭代。没有使用 FEM 拟合、经验材料参数或运行时标定文件。

## 1　如何阅读推导

| 待解决的问题 | 推导 | 实现 |
| --- | --- | --- |
| 温度场如何满足理想界面和外边界，为什么只需求一个标量 | [弱形式、谱测度、盒 Green 核、温度场及守恒界](solder-green/field.md) | [两个方向的入口](../../src/solder/green.rs) |
| 正方格的零高度偶极项从哪里来，怎样压缩多次返回 | [面内晶格反射与 X16](solder-green/lateral.md) | [lateral.rs](../../src/solder/green/lateral.rs) |
| 横向间隙和基体导热率同时减小时如何计算 | [窄隙联合极限、六截面及稳定求值](solder-green/narrow.md) | [narrow.rs](../../src/solder/green/narrow.rs) |
| 如何分离贯通项与邻列反射，四个通道怎样消元 | [厚向 Green 级数和 G4](solder-green/axial.md) | [axial.rs](../../src/solder/green/axial.rs) |
| 薄层、狭缝和小端圆决定哪些系数 | [接触角谱隙与薄层阶数](solder-green/spectrum.md) · [圆盘扩散热阻](solder-green/disk.md) · [接触内解和对数项](solder-green/contact.md) | [单列矩](../../tools/green/axial.py) |
| 离线系数如何复算 | [取点、截断、归一化与余项](solder-green/projection.md) | [生成程序](../../tools/green/generate.py) · [展开系数](../../src/solder/green/coefficients.rs) |
| 怎样区分有限式和 FEM 网格各自的误差 | [试场能量区间](solder-green/bounds.md) · [方壁导纳界](solder-green/wall.md) | [两档 FEM 与区间回归](../../tests/fem/sweep.rs) · [独立极限](../../tests/green.rs) |

## 2　主公式

取母球半径为长度单位。全胞为 $[-1/d,1/d]^2\times[-t,t]$，焊料为单位球在全胞内的部分。定义
$$
t=H/D,\quad d=D/p,\quad c=\sqrt{(1-t)(1+t)},\quad
f_0=\frac{\pi d^2}{4},\quad m=1-\frac{t^2}{3},\quad f=f_0m,
$$
$$
\lambda=k_b/k_s,\qquad\beta=\frac{1-\lambda}{1+\lambda},\qquad r_\beta=\frac{2\lambda}{1+\lambda}.
$$

加载方向的两个端面各自等温，另四面绝热。面内与厚向分别解两个边值问题。面内上、下表面绝热，厚向上、下表面定温。方阵的四重对称性给出 $k_x=k_y$。两种推导中的圆柱均为分解 Green 核的辅助面，方壁作用由完整正方晶格或相应外域导纳保留。

### 面内 X16

令 $X=2t-1$，$Y=2[1-(1-d^2)^{1/4}]/[1-(1-0.997^2)^{1/4}]-1$，$W=1-2\sqrt{r_\beta}$。常规区有
$$
F_{16}=\sum_{i+j+k\le16}a_{ijk}X^iY^jW^k,\qquad
\boxed{k_x=k_y=k_b\left(1+\frac{2\beta f}{1-\beta(f+F_{16})}\right).}
$$
有理外形来自零高度偶极自作用的精确消元。$F_{16}$ 是其余反射的标量投影，16 指总次数。横向间隙参数 $\eta=\sqrt{1-d^2}/d$。$\eta\ge0.08$ 时用上述公式，$d\ge0.997$ 时用六个参考面与 digamma 过渡项，两者之间按 $\eta$ 做三次衔接。$\eta<0.02$ 已在六个参考面之外，结果含外推。

### 厚向 G4

令 $u=t/(1+c)$，$v=1-\sqrt{1-u}$，$U=c/(c+\pi\lambda)$。用 `SHAPE`、`LOCAL`、`REMAINDER` 的多项式分别记作 $\mathcal A,\mathcal J_2,\mathcal F$，自变量均从 $[0,1]$ 线性映到 $[-1,1]$ 后代入。取

$$
\begin{aligned}
b&=t^3[\mathcal A(u)-mc\log(c)/4],\qquad G=\frac{mc}{c+b},\qquad R_g=\frac{mb}{c+b},\\
\mathcal H&=U^2\mathcal J_2(U)-\log(\lambda+c/\pi),\\
Z&=G+r_\beta\left[R_g+\beta t^4(2\mathcal H+\mathcal F(v,\lambda^{1/4}))-2\beta t^3 P\right],\\
\boxed{k_z}&=k_b+(k_s-k_b)f_0Z .
\end{aligned}
$$

$P$ 由 `COUPLING`、`INTERNAL` 和 `SQUARE` 给出，取高度 $n=1,2$ 与角阶 $j=0,4$ 的四个通道。通过两次[对称二阶消元](solder-green/axial.md)写成标量式。$G$ 近似高反差的贯通形状因子，$R_g=m-G$ 单独求值，以保留薄层的小量。当 $c<\min(1/400,\lambda/\pi)$ 时，对 $Z=r_\beta m+\beta W_c$ 中的 $W_c$ 按[圆盘内解坐标](solder-green/contact.md)做端点插值。

## 3　可用范围和复核

- 同材时精确返回材料导热率。弱反差一阶由体积分数决定。坐标与材料反差均无量纲。有限投影不保证所有连续解的高阶系数。程序检查两方向的调和、算术界和最终有限正值，异常时直接报错。
- [550 例对照](solder-reduction.md)覆盖至 $D/p=0.992$、$H/D=0.9993$，均使用常规区。另用高阶反射求和检查窄隙支路，用试温和守恒试流检查小接触圆支路。离线计算的能量区间只针对给定的厚向算例。
- 在极薄、极密且高反差同时出现时，投影变量和间隙尺度随参数变化很快。相似匹配属于有限近似，未证明全域一致误差。实际校核应同时观察加密误差。缺位排布、焊盘、非理想接触及邻层热阻均超出本单胞模型。

## 理论来源

以下文献支持所列数学工具。正方形混合边界截球的分离、X16 和 G4 的选阶、接触拼接与实际系数均为本项目的推导与数值选择。

| 依据 | 本文使用范围 |
| --- | --- |
| [Bergman 1978](https://doi.org/10.1016/0370-1573%2878%2990009-1)、[Milton 1980](https://doi.org/10.1063/1.91895)、[Golden 与 Papanicolaou 1983，§4](https://www.math.utah.edu/~golden/docs/publications/Golden_Papanicolaou_CMP_1983.pdf#page=8) | 两相复合材料的解析延拓、正谱测度与有效参数界 |
| [Costabel 1988](https://doi.org/10.1137/0519043)、[Roy 2023](https://doi.org/10.1098/rspa.2023.0195) | Lipschitz 边界的层势与通过界面反复计算反差矩的方法 |
| [Moulinec、Suquet 与 Milton](https://arxiv.org/abs/1711.05880) | Lippmann–Schwinger 方程及 Neumann 展开的收敛与离散误差 |
| [Godin 2012](https://arxiv.org/abs/1201.1419)、[McPhedran 与 McKenzie 1978](https://doi.org/10.1098/rspa.1978.0031)、[Zick 1983](https://doi.org/10.1016/0017-9310%2883%2990051-0) | 周期圆柱的二维零模、球阵列多极展开与边界积分。贯通的截球需另行处理接触圆 |
| [Batchelor 与 O’Brien 1977](https://doi.org/10.1098/rspa.1977.0100) | 高导颗粒窄隙内的集中通量和对数行为 |
| [NIST DLMF §10.28](https://dlmf.nist.gov/10.28)、[§10.44](https://dlmf.nist.gov/10.44)、[§14.20](https://dlmf.nist.gov/14.20)、[§5.11](https://dlmf.nist.gov/5.11) | Bessel 函数的 Wronskian 与平移、Mehler–Fock 变换及 digamma 渐近式 |
