# 单胞 FEM 与边界条件

[JSON 接口](cli-interface.md) · [几何与快速算法](../decisions/equivalence.md) · [对照与收敛结果](../reference/README.md)

## 1　如何调用

对原有 TSV、C4 或 BGA 输入，将 `method` 设为 `"fem"` 即可。省略 `method` 时，满方阵 TSV 使用 `multipole`，满方阵 C4、BGA 使用 [`green`](../reference/solder-green.md)，其他布局使用 `mg`。快速算法与 FEM 共用几何、材料、密度和比热。程序在内存中建网并求解，不需要材料分布图、网格文件、Python 或外部有限元软件。

```json
{
  "type": "tsv",
  "diameter_um": 16,
  "pitch_um": 40,
  "liner_thickness_um": 1,
  "method": "fem"
}
```

在项目根目录运行 `cargo build --release --locked` 后，执行以下命令。最后一条命令将结果写入文件。

```powershell
.\target\release\arrayeq.exe examples\tsv_fem.json
.\target\release\arrayeq.exe examples\bga_fem.json
.\target\release\arrayeq.exe examples\c4_fem.json -o out\c4_fem.json
```

第一条命令的结果约为

```json
{
  "kx": 114.366904,
  "ky": 114.366904,
  "kz": 175.202371,
  "density": 3155.041136,
  "specific_heat": 589.009004
}
```

三轴热导率的单位为 W/(m·K)，密度为 kg/m³，质量比热为 J/(kg·K)。实际输出保留双精度。诊断只走标准错误。

## 2　网格与收敛设置

- **固定边界**　TSV、C4 和 BGA 都取 1/8 单胞，加载方向两端等温，其余面绝热。
- **需要检查网格影响**　建议从 `mesh = 8` 和 `relative_tolerance = 0.005` 开始。程序比较 4 与 8 两档，返回 8 的结果。接触圆很小或相邻互连接近相切时，建议再比较 8 与 10。

以下输入使用 Li 第一层的材料和尺寸，并检查网格 4 和 8 的结果差异。

```json
{
  "type": "c4",
  "diameter_um": 90,
  "pitch_um": 200,
  "height_um": 70,
  "metal": "sn63",
  "base": "li_uf",
  "method": "fem",
  "fem": {
    "mesh": 8,
    "relative_tolerance": 0.005
  }
}
```

| `fem` 子字段 | 默认值 | 约定 |
| --- | --- | --- |
| `mesh` | `6` | 2 到 10 的整数。控制各子区域分段数，数值越大网格越密 |
| `relative_tolerance` | 省略 | 0 与 1 之间的相对变化阈值，0.005 表示 0.5%。启用时 `mesh` 至少为 4 |

`fem` 对象仅供 `method = "fem"` 使用。几何长度均用 µm。TSV 的直径为芯径，衬层厚度取单侧。C4 与 BGA 使用[焊后最大横径和层高](cli-interface.md#焊点尺寸)，分别填入 `diameter_um` 和 `height_um`。

在本机 Windows x64 的 release 构建中，一个直径 500 µm、节距 800 µm、高度 400 µm 的 BGA 等温算例，网格 6、8、10 的单次耗时约为 0.4、1.3、4.2 秒，进程峰值工作集约为 75、230、603 MiB。耗时与可用内存随硬件、载荷和几何变化。批量评估建议先跑快速算法，再对关键层精算。

## 3　模拟的几何与边界

单胞为中心对称的正方形阵列，边长为节距 $p$，厚度为 $H$。TSV 为贯穿直柱及可选同心衬层。C4 和 BGA 为两端等大接触圆的对称截球，半径随高度按 $r(z)=\sqrt{D^2/4-z^2}$ 变化，$-H/2\le z\le H/2$。基体填满余下空间。

若只给总数和面积，按 $p_\text{eff}=\sqrt{A/N}$ 换算到相同长度单位。填位率为 $q$ 时，取 $p_\text{eff}=p/\sqrt{q}$。两种输入只确定平均面密度，FEM 使用该密度的规则方阵。局部缺球、成簇排布和边缘热点无法据此恢复。空阵列直接返回纯基体。

求解稳态、无内热源的导热方程 $\nabla\cdot(k\nabla T)=0$。各相导热率为标量常数。相邻材料界面温度连续，法向热流守恒。忽略界面热阻、对流和辐射。

| 工况 | 冷热端位置 | 其余四面 | 全胞长度 $L$ | 全胞端面积 $A_\perp$ |
| --- | --- | --- | ---: | ---: |
| 面内 `kx` | $x=-p/2$ 和 $x=p/2$ | 两个 $y$ 面和两个 $z$ 面绝热 | $p$ | $pH$ |
| 厚向 `kz` | $z=-H/2$ 和 $z=H/2$ | 两个 $x$ 面和两个 $y$ 面绝热 | $H$ | $p^2$ |

`ky = kx` 来自正方阵列的旋转对称性。以上横向绝热面对应居中、对称排布的零法向热流镜面。程序不接受任意图案或一般周期配对约束。

### 1/8 单胞的等温与绝热边界

冷热端各自保持均匀温度，两端之间给定温差。不同材料可以承担不同的局部热流。由端面节点反力之和得到总传热功率 $Q$，

$$
k_\mathrm{eff}=\frac{Q L}{A_\perp\Delta T}.
$$

温度相对冷热端均温在加载方向关于中面反对称。程序取八分之一单胞，在加载中面和热端指定归一化温度 0 和 1，计算时配对使用缩减后的长度、截面积和热流。厚向再利用 $x=y$ 的镜面对称性共享自由度。

直壁 TSV 两端等温时，面内解与 $z$ 无关，厚向解为线性。此时使用归一化单位半高及一个厚向二次单元即可，仍在两个方向组装并求解有限元方程。厚向数值应随曲面离散加密趋近面积并联精确值。

在实际计算域 $[0,p/2]\times[0,p/2]\times[0,H/2]$ 内，面内求解取 $L=p/2$、$A_\perp=pH/4$，厚向求解取 $L=H/2$、$A_\perp=p^2/4$。加载方向的中面允许热量穿过。另两个中面因温度镜面对称而绝热。提取导热率时无需再乘 8。

## 4　离散、收敛与失败处理

- 在方形中心块和径向环带上布置 27 节点二次等参六面体。芯、衬层和基体共享界面节点。截球沿圆心角分层，在接触圆附近加密。焊料内部的网格从轴线平滑过渡到球面，减轻接触圆很小时单元过度倾斜的问题。曲面由二次单元逼近，储热始终采用解析体积分数。
- 每单元采用 $3\times3\times3$ 高斯体积分。用 $3\times3$ 高斯积分校验端面面积。稀疏刚度矩阵经对称对角缩放后用 Cholesky 分解求解。
- 每次求解检查积分点雅可比、端面面积、有限正数以及热端、冷端和能量一致性。冷热功率与能量复核的相对容差均为 $10^{-6}$，这是离散方程平衡检查。
- 若给出 `relative_tolerance`，对同一边界再求解 $n_c=\lfloor n/2\rfloor$ 的较粗网格。对 $i=x,z$，计算 $e_i=|k_i(n_c)/k_i(n)-1|$。仅当 $\max(e_x,e_z)$ 不超过指定阈值时，输出细网格结果。此功能用于检查相邻计算的变化，不自动加密，也不能保证真实误差。
- 收敛检查失败时，错误信息给出两方向的相对变化。可在允许范围内提高 `mesh`，或分别运行两档网格检查变化。单元退化时优先检查接触圆、球间隙、衬层厚度和材料反差。失败返回非零退出码，保留 `-o` 指定的原文件，不回退到快速算法。

## 5　Rust 调用

JSON 调用可直接用 `arrayeq::calculate`。对已解析的配置，可以在同一段 Rust 代码里计算两种结果。

```rust
let bytes = br#"{"type":"tsv","diameter_um":16,"pitch_um":40,"liner_thickness_um":1}"#;
let mut cfg = arrayeq::parse(bytes)?;
let fast = arrayeq::equivalent(&cfg)?;
cfg.fem = Some(arrayeq::FemOptions {
    mesh: 8,
    relative_tolerance: Some(0.005),
});
let fine = arrayeq::fem::solve(&cfg)?;
```

`arrayeq::fem::solve` 显式选用单胞求解器，保留原配置的 `method`。统一分派接口 `arrayeq::equivalent` 按 `cfg.method` 执行，设置 `cfg.fem` 时需要同时设为 `arrayeq::Method::Fem`。
