# arrayeq 命令行和 JSON 接口

[返回快速开始](../../README.md) · [单胞 FEM](fem.md) · [选择算法](../decisions/equivalence.md) · [案例和参考值](../../cases/README.md)

## 1　命令行

```text
arrayeq [CONFIG] [-o OUTPUT]
```

| 参数 | 行为 |
| --- | --- |
| `CONFIG` | UTF-8 JSON 文件路径。省略或填写 `-` 时从标准输入读取到 EOF。支持 UTF-8 BOM |
| `-o`、`--output` | 省略或填写 `-` 时只向 stdout 写结果 JSON。指定文件时只写该文件，stdout 留空 |
| `-h`、`--help` | 打印命令帮助 |
| `-V`、`--version` | 打印版本号 |

输入、输出的相对路径都相对于当前工作目录。文件输出会自动创建父目录，先在目标目录写入临时文件，再替换原文件。目录、符号链接和与输入相同的文件不能作为输出。所有物理参数都放在 JSON 中。一次只处理一个对象。上游程序应在写入后关闭 stdin，并分别读取 stdout 和 stderr。

```powershell
.\target\release\arrayeq.exe examples\tsv.json --output out\tsv.json
Get-Content -Raw -Encoding utf8 examples\c4.json | .\target\release\arrayeq.exe -
'{"type":"bga","diameter_um":500,"height_um":400,"pitch_um":800}' | .\target\release\arrayeq.exe -
```

若 Windows PowerShell 5.1 管道中包含非 ASCII 材料名，建议直接传 UTF-8 文件路径，或先设置 `$OutputEncoding = [System.Text.UTF8Encoding]::new($false)`。

## 2　输入

文件最外层是一个 JSON 对象。字段名、类型名、材料名和算法名区分大小写。数量用整数，其他数值用 JSON 数字。不能有注释、未知字段、重名字段或尾随第二个对象。可选尺寸与材料引用传 `null` 视为未提供。

### 最小配置

```json
{"type":"tsv","diameter_um":16,"pitch_um":40,"liner_thickness_um":1}
```

```json
{"type":"c4","diameter_um":90,"pitch_um":200,"height_um":70}
```

```json
{"type":"bga","diameter_um":500,"pitch_um":800,"height_um":400}
```

### 尺寸与阵列

| 字段 | 适用范围 | 约定 |
| --- | --- | --- |
| `type` | 必填 | `tsv`、`c4` 或 `bga`。另接受 `bump` 作为 `c4` 的别名 |
| `diameter_um` | 必填 | TSV 填芯径，C4 和 BGA 填[焊后最大横径](#焊点尺寸)。单位 µm，正数 |
| `pitch_um` | 节距模式 | 两个中心间距，µm，正数。假设正方阵列。与 `count`、`area_mm2` 互斥 |
| `occupancy` | 仅节距模式可选 | 填位率，取 0 到 1，默认 1。已知 80% 有球时填 0.8 |
| `count` | 总数模式 | 实际互连数量，非负整数，最大 $2^{53}$。与 `area_mm2` 成对出现 |
| `area_mm2` | 总数模式 | 等效层的整个覆盖面积，mm²，正数。应包含准备一起均质化的空白区域 |
| `liner_thickness_um` | TSV | 单侧径向衬层厚度，µm，非负。芯径加两侧衬层厚度须小于节距。显式 0 表示无衬层。缺省按 0 计算并向 stderr 提示 |
| `height_um` | C4、BGA 必填 | 回流后的实际层高，µm，正数。直壁 TSV 可省略，高度不影响等温工况的整层导热率 |
| `metal`、`base`、`liner` | 可选 | 引用材料名。`liner` 只在 TSV 单侧厚度为正时有效 |
| `materials` | 可选 | 本层自定义材料字典，同名定义优先于内置常数 |
| `method` | 可选 | 默认 `auto`。见第 4 节 |
| `fem` | 仅 `method = "fem"` 可选 | 单胞求解选项对象。默认网格 6，两方向均采用两端等温，不做额外粗网格复算 |

**阵列定义二选一**。规则满方阵给 `pitch_um`。已知实际填位率时可再给 `occupancy`。只有实际颗数时填写 `count` 和 `area_mm2`，无需行列、坐标或节距。缺位或只知道总数时仅保留平均密度，默认使用面内 MG。实际数量或填位率为 0 时返回纯基体物性，其他输入仍须符合约束。

例：芯片 2.7 × 2.7 mm²，100 个焊点，最大横径 120 µm，焊后高度 100 µm。覆盖面积为 7.29 mm²，等效节距为 270 µm。

```json
{
  "type": "c4",
  "diameter_um": 120,
  "height_um": 100,
  "count": 100,
  "area_mm2": 7.29
}
```

### 焊点尺寸

C4 和 BGA 的 `diameter_um` 填**焊后最大横径** $D$，沿焊点中部最宽处量取。`height_um` 填上下接触面之间的距离 $H$。回流前球径、焊盘外径和接触圆直径都不能直接代入 `diameter_um`。

![BGA 单胞剖面，焊后最大横径 500 µm，层高 400 µm，节距 800 µm，推算接触圆直径 300 µm](images/solder-joint.svg)

图中 [BGA 示例](../../examples/bga.json) 的 `diameter_um` 填 500，`height_um` 填 400，`pitch_um` 填 800。上下接触圆的直径均为 $\sqrt{D^2-H^2}=300$ µm，无需输入。使用默认材料和算法时，整层厚向热导率 `kz` 约为 11.57 W/(m·K)。

尺寸须满足 $0<H<D<p$，以保证接触圆有正面积、相邻焊点之间有间隙。$p$ 为实际节距，即使给出填位率也按实际节距检查。总数模式下改用等效节距。

## 3　材料预设与自定义

默认 TSV 采用 `cu`、`oxide`、`si`，C4 采用 `sac305` 和 `epoxy`，BGA 采用 `sac305` 和 `air`。预设用于演示与早期估计，材料常数来源见[参考资料](../reference/README.md)。

| 名称 | 材料 | k，W/(m·K) | ρ，kg/m³ | cₚ，J/(kg·K) |
| --- | --- | ---: | ---: | ---: |
| `cu` | 铜 | 390 | 8930 | 385 |
| `oxide` | SiO₂ | 1.5 | 2200 | 745 |
| `si` | 硅 | 150 | 2330 | 700 |
| `sac305` | SAC305 焊料 | 58.7 | 7490 | 232 |
| `epoxy` | 环氧底填 | 0.8 | 1210 | 1172 |
| `air` | 静止空气 | 0.0261 | 1.1614 | 1007 |
| `sn63` | Sn63Pb37 | 50.9 | 8400 | 150 |
| `li_uf` | Li 2022 算例底填 | 0.2 | 1120 | 1400 |
| `pb90` | Pb90Sn10 | 36 | 10750 | 142 |

每个自定义材料包含与 `rdleq` 相同的 `k_w_mk`、`density_kg_m3`、`specific_heat_j_kgk` 三个字段，全部为有限正数。自定义值仅影响当前对象。名称非空且不带首尾空格。示例中 `metal` 引用预设，`base` 引用自定义材料。

```json
{
  "type": "c4",
  "diameter_um": 90,
  "pitch_um": 200,
  "height_um": 70,
  "metal": "sn63",
  "base": "underfill_a",
  "materials": {
    "underfill_a": {
      "k_w_mk": 0.2,
      "density_kg_m3": 1120,
      "specific_heat_j_kgk": 1400
    }
  }
}
```

焊点的 `closed`、`green`、`compact`、MG 和分片对照法要求焊料导热率不低于基体。`volume` 和 `fem` 无此限制。没有衬层的 TSV 无需指定 `liner`。

## 4　算法选择

建议先省略 `method`。各模式使用同一套密度与比热算法，只改变导热率的计算。

| `method` | 面内 | 厚向 | 适用对象 |
| --- | --- | --- | --- |
| `auto` | 满方阵 TSV 用 `multipole`，满方阵焊点用 `green`，其他布局用 `mg` | TSV 面积并联，满方阵焊点用 `green`，其余焊点用两界调和估计 | 全部 |
| `fem` | 三维六面体单胞，沿 x 加载，`ky = kx` | 同一几何沿 z 加载 | 全部，非满布时按等效方阵近似 |
| `multipole` | 同心柱 1、3、5、7 阶多极展开 | 面积并联 | 仅给出节距且满布的 TSV |
| `rayleigh` | 分片 Rayleigh，16 点 Gauss–Legendre 积分 | 两界调和估计 | 仅给出节距且满布的 C4 和 BGA |
| `closed` | 方阵多极有限和、三维偶极近似 | 绝热形状因子和有限反差闭式延拓 | 仅给出节距且满布的 C4 和 BGA |
| `green` | X16 总次数展开和窄隙延拓 | G4 接触内解和方阵四通道传播 | 仅给出节距且满布的 C4 和 BGA |
| `compact` | 五阶界面方程 | 两相分别消元，四阶界面方程 | 仅给出节距且满布的 C4 和 BGA |
| `mg` | TSV 包覆圆柱 MG，焊点分片 MG 闭式 | TSV 面积并联，焊点两界调和估计 | 全部 |
| `volume` | 真实体积分数算术平均 | 同面内，三轴相等 | 全部，作基线 |
| `series_parallel` | 每条热路内部串联，再将条带并联 | TSV 面积并联，焊点两界调和估计 | 全部，作对照 |
| `parallel_series` | 每条截面内部并联，再沿热流方向串联 | TSV 面积并联，焊点两界调和估计 | 全部，作对照 |
| `li2022` | 按 Li 式 (15)–(29) 印刷口径的微分法 | 式 (13) 等温切片上界 | 仅 C4 和 BGA |

`parallel_series` 对截球逐片使用实际截面半径，`li2022` 按印刷式在弦长中使用母球半径，二者有细微差别。[推导与边界](../decisions/equivalence.md)列出细节。只有总数或填位率小于 1 时，显式指定满方阵算法会报错，`auto` 自动选择 MG。

### 焊点的默认算法与对照

给出节距且满布的 C4 或 BGA，省略 `method`、指定 `"method": "auto"` 和指定 `"method": "green"` 三种写法等价，均采用面内 X16 和厚向 G4。无需指定展开阶数。

要复现原默认导热率，可显式选择 [`"method": "closed"`](../../examples/c4_closed.json)。`green` 和 `closed` 运行时均无需数值积分或矩阵分解。[`"method": "compact"`](../../examples/c4_compact.json) 提供定阶积分与最高五阶线性方程的交叉检查。以上三种方法均不接受 `fem` 设置。

下例[显式指定 `green`](../../examples/c4_green.json)。将 `type` 改为 `bga` 同样适用。省略 `occupancy` 或置为 1，必须给出 `pitch_um`。即使面密度相同，也不能用 `count` 和 `area_mm2` 代替真实节距。

```json
{
  "type": "c4",
  "diameter_um": 90,
  "height_um": 70,
  "pitch_um": 200,
  "metal": "sn63",
  "base": "li_uf",
  "method": "green"
}
```

此例得到 `kx = ky ≈ 0.262363485`、`kz ≈ 5.607063712` W/(m·K)。密度和比热仍按真实体积分数与质量计算。`green` 只给整层物性，计算超出物理范围时报错。接近横向相切或接触圆极小时请参阅[近似范围](../reference/solder-green.md)和[精度与计时](../reference/solder-reduction.md)。

### 可选单胞精算

只需添加 `"method": "fem"`。下例另指定网格 8，并用网格 4 检查变化是否在 0.5% 内。

```json
{
  "type": "c4",
  "diameter_um": 90,
  "pitch_um": 200,
  "height_um": 70,
  "metal": "sn63",
  "base": "li_uf",
  "method": "fem",
  "fem": { "mesh": 8, "relative_tolerance": 0.005 }
}
```

`mesh` 为 2 至 10 的整数。所有 FEM 算例固定使用 1/8 单胞，加载方向两端各自等温，其余面绝热。`relative_tolerance` 可选，取 (0,1) 内的数，要求 `mesh ≥ 4`。详见[单胞 FEM 与边界条件](fem.md)。

## 5　输出与故障处理

成功时输出一个扁平对象。无外层数组、单位字典、模型信息、图表或 MaterialMap。下例为第 3 节自定义底填配置使用 `auto` 的结果。

```json
{
  "kx": 0.26236348481326827,
  "ky": 0.26236348481326827,
  "kz": 5.607063712060975,
  "density": 2044.361278441237,
  "specific_heat": 747.858230134498
}
```

| 输出字段 | 含义 | 单位 |
| --- | --- | --- |
| `kx`、`ky` | 层内两轴热导率，本版假设两者相同 | W/(m·K) |
| `kz` | 垂直于层面的热导率 | W/(m·K) |
| `density` | 整层质量除以整层体积 | kg/m³ |
| `specific_heat` | 整层总热容除以整层质量 | J/(kg·K) |

导入其他软件时按字段名解析，不依赖小数位数或键顺序。面积与厚度仍由调用方掌握。例如实物层厚 $H$ 用 µm 表示时，单位面积热阻的数值为 $H/k_z$，单位 K·mm²/W。

| 退出码 | 行为与排查 |
| --- | --- |
| `0` | 计算成功。显式给出衬层厚度时可避免缺失衬层提示。帮助及版本命令也返回 0 |
| `1` | 数据、求解或 I/O 失败。stderr 指明错误来源。先核对字段名与单位、阵列输入是否冲突、焊点直径含义和材料名。检查输出是否与输入重叠、目录是否可写 |
| `2` | 命令行选项错误。用 `--help` 核对用法 |

配置、模型或文件写入失败时不会向 stdout 输出错误 JSON 或部分计算结果。重定向符号 `>` 可能由 shell 提前清空文件，需保护原结果时用 `-o`。

## 6　作为 Rust 库

```rust
let input = br#"{"type":"tsv","diameter_um":16,"pitch_um":40,"liner_thickness_um":1}"#;
let properties = arrayeq::calculate(input)?;
let output = serde_json::to_string(&properties)?;
```

需要复用配置或切换对照法时，用 `arrayeq::parse` 读取，再调用 `arrayeq::equivalent(&config)`。物理约束在求解入口统一检查。缺衬层和 FEM 等效节距提示由 CLI 输出，库本身不读写标准流。精算设置可通过 `arrayeq::Method::Fem` 和 `arrayeq::FemOptions` 指定。
