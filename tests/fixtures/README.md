# 单胞回归夹具

[TSV](tsv.json) · [C4](c4.json) · [BGA](bga.json) · [焊点方法对照](../../docs/reference/solder-reduction.md)

三份单胞文件各含一个 JSON 数组。可按 `case` 选出一条记录，把 `input` 直接交给 CLI。每条输入都完整列出材料常数，单独取出后无需补充材料表。论文原例另见 [cases/](../../cases/README.md)。

[green-axial.json](green-axial.json) 单独保存 550 条厚向连续解参考区间，键为单胞编号，值为 `[下界, 上界]`，单位 W/(m·K)。区间来自[可行试温、守恒试流与方壁能量夹逼](../../docs/reference/solder-green/bounds.md)。这份数据不参与任何模型制表，也不改变 `baseline` 或 `candidate` 的含义。

| 编号中的批次 | TSV | C4 | BGA | 用途 |
| --- | ---: | ---: | ---: | --- |
| `ref` | 104 | 60 | 30 | 参数扫描，覆盖衬层厚度、节距、横径和层高 |
| `cell` | 10 | 10 | 10 | 代表性单胞，包括 Rao、Li、Fan 及变尺寸工况 |
| `hold` | 0 | 10 | 10 | 扩展几何，使用 SAC305 焊点 |
| 无批次词 | 0 | 270 | 30 | 10 档材料反差 × 30 种几何 |
| `probe` | 0 | 64 | 8 | 扩展材料反差，包含小球间隙和小接触圆 |
| `bench` | 0 | 12 | 6 | 默认计时的 18 组单胞 |
| `check` | 0 | 20 | 10 | 固定闭式近似和小矩阵方法后计算的 30 组留出对照 |
| **合计** | **114** | **446** | **104** | **664 条** |

不同批次有少量重复几何，按用途分别统计。每个编号使用小写字母、数字和短横线，格式为“金属-基体-批次-序号”。300 组扫描省略批次词，末两位直接标识几何。`p` 在编号数字中表示小数点。

## 记录字段

| 字段 | 含义 |
| --- | --- |
| `case` | 算例编号，例如 `sn-uf-12` |
| `input` | 满方阵输入。几何单位 µm。`metal`、`base` 和可选 `liner` 仅指向本条 `materials` 内的 `core` 或 `solder`、`matrix` 和 `shell` |
| `input.materials` | 解析式和 FEM 都按 `input.metal`、`input.base` 引用的名称读取 `k_w_mk`。TSV 的衬层由 `input.liner` 引用，无衬层时省略 |
| `baseline` | 固定的回归基线。TSV 对应 `multipole` 与厚向并联，C4、BGA 对应 [`closed`](../../docs/reference/solder-closed.md) |
| `candidate` | 对照算法。TSV 采用包覆圆柱 MG 与厚向并联，C4、BGA 采用 [`compact`](../../docs/reference/solder-compact.md) |
| `fem8` / `fem10` | 同一相分布下内置三维显式 FEM 的网格 8 和 10 结果，按实际网格命名 |

四个结果对象均只含 `kx` 和 `kz`，单位为 W/(m·K)。方阵对称性给出 `ky = kx`。材料的 `density_kg_m3` 和 `specific_heat_j_kgk` 分别使用 kg/m³ 和 J/(kg·K)。两种模型使用相同的质量、储热计算式。边界与精算设置见[单胞 FEM](../../docs/arrayeq使用说明/fem.md)。

## 焊点参数扫描

| 前缀 | 金属与基体 | 适用批次 |
| --- | --- | --- |
| `cu-si` | 铜芯和硅，正衬层厚度时含 SiO₂ | TSV |
| `sn-uf` | Sn63Pb37 和低导热底填 | C4 |
| `sn-air` | Sn63Pb37 和空气 | BGA |
| `sac-epoxy` | SAC305 和环氧底填 | C4 |
| `sac-air` | SAC305 和空气 | BGA |
| `pb-epoxy` | Pb90Sn10 和环氧底填 | C4 |
| `pb-r…` | Pb90Sn10 和自定义基体，数字为焊料与基体导热率之比 | C4、BGA |

**300 组扫描**中，C4 节距 200，BGA 节距 1000。用 `sac-air`、`sn-uf`、`sac-epoxy`、`pb-epoxy` 与 `pb-r10`、`pb-r6`、`pb-r4`、`pb-r3`、`pb-r2`、`pb-r1p2` 共十种组合。末两位从 1 开始，分别表示以下两行中的位置。

- 最大横径节距比 $D/p$ 依次为 0.28、0.48、0.67、0.88、0.975。
- 高径比 $H/D$ 依次为 0.38、0.61、0.82、0.89、0.965、0.997。

例如 `sn-uf-12` 的 $D/p=0.28$、$H/D=0.61$，最大横径 56、层高 34.16、节距 200。C4 的 `pb-r…` 基体密度和比热固定为 1210 和 1172，仅改变导热率研究材料反差，不代表特定底填产品。

**72 组扩展反差算例**使用 `sac-air`、`sn-uf`、`sac-epoxy` 和 `pb-r1p5`、`pb-r2p5`、`pb-r3p6`、`pb-r5`、`pb-r8`、`pb-r24`。各组共用下列八种尺寸比例，`probe-01` 至 `probe-06` 在 300 组扫描的几何范围内，最后两组分别考察更小的球间隙和接触圆。

| 序号 | 01 | 02 | 03 | 04 | 05 | 06 | 07 | 08 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| $D/p$ | 0.35 | 0.59 | 0.78 | 0.925 | 0.95 | 0.97 | 0.99 | 0.73 |
| $H/D$ | 0.49 | 0.765 | 0.925 | 0.56 | 0.986 | 0.994 | 0.45 | 0.999 |

**18 组计时单胞**共用焊料热导率 36 W/(m·K)。C4 节距 200 µm，`pb-r12`、`pb-r80` 的基体热导率分别为 3 和 0.45 W/(m·K)。BGA 节距 1000 µm，`pb-r1000` 使用热导率 0.036 W/(m·K) 的假设气体。`bench` 批次参与常规回归，也用于各方法的现场计时。

| 序号 | 01 | 02 | 03 | 04 | 05 | 06 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| $D/p$ | 0.32 | 0.54 | 0.80 | 0.94 | 0.985 | 0.985 |
| $H/D$ | 0.55 | 0.87 | 0.72 | 0.97 | 0.48 | 0.998 |

**30 组独立留出对照**使用热导率为 36 W/(m·K) 的焊料。C4 节距 200 µm，`pb-r7p5` 和 `pb-r40` 的基体热导率分别为 4.8 和 0.9 W/(m·K)。BGA 节距 1000 µm，`pb-r1200` 使用热导率为 0.03 W/(m·K) 的假设气体。每种材料取以下十个尺寸组合。`check-05` 和 `check-10` 分别把接触圆缩小和排布加密至原有范围以外。

| 序号 | 01 | 02 | 03 | 04 | 05 | 06 | 07 | 08 | 09 | 10 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| $D/p$ | 0.20 | 0.42 | 0.51 | 0.63 | 0.76 | 0.805 | 0.918 | 0.96 | 0.982 | 0.992 |
| $H/D$ | 0.32 | 0.687 | 0.935 | 0.956 | 0.9993 | 0.994 | 0.735 | 0.405 | 0.925 | 0.64 |

## 复算方法

在项目根目录打开 PowerShell。替换文件名和编号即可切换算例。下面在内存中更换计算方法，原文件保持不变。

```powershell
cargo build --release --locked
$exe = '.\target\release\arrayeq.exe'
$rows = Get-Content -Raw -Encoding UTF8 tests\fixtures\c4.json | ConvertFrom-Json
$config = ($rows | Where-Object case -EQ 'sn-uf-12').input
$config | ConvertTo-Json -Depth 8 -Compress | & $exe -
$config | Add-Member -NotePropertyName method -NotePropertyValue 'green'
$config | ConvertTo-Json -Depth 8 -Compress | & $exe -
$config.method = 'compact'
$config | ConvertTo-Json -Depth 8 -Compress | & $exe -
$config.method = 'fem'
$config | Add-Member -NotePropertyName fem -NotePropertyValue @{ mesh = 8 }
foreach ($mesh in 8, 10) {
    $config.fem.mesh = $mesh
    $config | ConvertTo-Json -Depth 8 -Compress | & $exe -
}
```

- `cargo test --release --locked --test fem equivalent_layers_against_explicit_cells` 逐例比较 `auto` 与显式默认方法。TSV 对应 `multipole`，C4、BGA 对应 `green`。另对照 TSV 的 MG。
- `cargo test --release --locked --test fem compare_solder_methods -- --nocapture` 复算 550 组 `closed`、`green` 和 `compact`，对照两档 FEM，分批次输出相对 FEM 10 的平均、P95、最大绝对相对偏差及对应单胞。
- `cargo test --release --locked --test green` 在夹具之外检查高阶 Green 级数参考点、接触端能量区间、物理极限和分支衔接。
- `cargo test --release --locked --test fem green_axial_error_against_energy_bounds -- --nocapture` 按试场区间两个端点计算预测的最大可能厚向相对误差。单例、平均、P95 上限分别为 0.04%、0.003%、0.015%。
- `cargo bench --locked --bench solder` 逐例计时，默认使用 18 条 `bench`，含 FEM 网格 6、8、10。附加 `-- --all-cases` 扩至 550 条，附加 `-- --all-cases --no-fem` 只运行等效模型。
- `cargo test --release --locked --test fem recompute_all_cells_at_mesh8 -- --ignored --nocapture` 用网格 8 复算全部 664 个单胞。最多并发求解 4 个单胞，每批显示进度。基准计时仍逐例串行。

逐方向以 `fem10` 为参照，`baseline`、`candidate` 和 `fem8` 对应方法的回归余量为各自记录偏差加 0.01 个百分点，允许结果向细网格解靠近。焊点另设相对 FEM 10 的偏差上限，`closed` 的面内和厚向分别为 2% 和 1.5%，`compact` 分别为 0.25% 和 0.4%。这些阈值用于本组回归。

满方阵焊点的新默认方法 `green` 从每条 `input` 现场计算，原夹具仍用 `baseline` 检查显式 `closed`。`green` 面内和厚向的单例上限分别为 0.04% 和 0.30%，全组平均上限为 0.001% 和 0.01%，P95 上限为 0.003% 和 0.04%。这些都是相对 FEM 10 的回归容差，包含网格误差。见[小接触圆的网格敏感性](../../docs/reference/solder-reduction.md)。
