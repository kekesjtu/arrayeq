# arrayeq · 阵列整层热物性

给出 TSV、C4 凸点或 BGA 焊球的直径、节距与衬层厚度或层高，`arrayeq` 就能计算包含周围介质在内的整层物性。一次输入一个 JSON 对象，直接返回 `kx`、`ky`、`kz`、`density` 和 `specific_heat`。默认走快速算法。需要精算时在同一份 JSON 中加入 `"method": "fem"`，程序会自动划分网格并求解三维单胞。两种方式都无需版图或外部求解器。

## 快速开始

在项目根目录打开 PowerShell。下列命令使用 `cargo build --release --locked` 生成的程序。若使用解压后的 Windows x64 发布包，请将命令中的 `target\release` 换成 `release`。

```powershell
.\target\release\arrayeq.exe examples\tsv.json
.\target\release\arrayeq.exe examples\c4.json
.\target\release\arrayeq.exe examples\bga.json -o out\bga.json
.\target\release\arrayeq.exe examples\c4_fem.json -o out\c4_fem.json
```

也可以把 JSON 直接送入标准输入。下面是铜芯直径 16 µm、节距 40 µm、单侧氧化层厚度 1 µm 的 TSV 方阵。

```powershell
'{"type":"tsv","diameter_um":16,"pitch_um":40,"liner_thickness_um":1}' | .\target\release\arrayeq.exe -
```

结果示意保留六位小数。实际输出保留双精度数值。

```json
{
  "kx": 114.366345,
  "ky": 114.366345,
  "kz": 175.202445,
  "density": 3155.041136,
  "specific_heat": 589.009004
}
```

三个热导率单位为 W/(m·K)，密度为 kg/m³，质量比热为 J/(kg·K)。`x`、`y` 沿层面，`z` 沿层厚。几何长度用 µm，整层覆盖面积用 mm²。

| 单层示例 | 需要提供的尺寸 | 默认材料 | 规则满方阵的默认算法 |
| --- | --- | --- | --- |
| [TSV](examples/tsv.json) | 芯径、节距、单侧衬层厚度 | 铜、二氧化硅、硅 | 面内四项多极展开，厚向面积并联 |
| [C4](examples/c4.json) | 焊后最大横径、节距、焊后层高 | SAC305、环氧底填 | 面内分片 Rayleigh，厚向两界调和估计 |
| [BGA](examples/bga.json) | 焊后最大横径、节距、焊后层高 | SAC305、静止空气 | 同 C4 |

- 没有节距时，可给[实际总数与整层面积](examples/c4_count.json)。这种输入和填位率不足 1 的阵列都默认使用面内 MG。
- C4 和 BGA 的 `diameter_um` 填[焊后最大横径](docs/arrayeq使用说明/cli-interface.md#焊点尺寸)，即焊点中部最宽处的直径。
- 无衬层时显式给 `"liner_thickness_um": 0`。遗漏时按无衬层计算，并在标准错误中提示。衬层会显著影响面内导热。
- 预设用于估算，已有材料数据时可[定义本层材料](examples/c4_materials.json)。模型仅覆盖指定层本体，不含邻层、焊盘和界面热阻。

## 单胞 FEM

把 `"method": "fem"` 加到原配置，或者直接运行 [TSV](examples/tsv_fem.json)、[C4](examples/c4_fem.json)、[BGA](examples/bga_fem.json) 的精算示例。默认值为 `mesh = 6`。两端各自等温，其余面绝热。分别计算面内和厚向，再用方阵对称性取 `ky = kx`。

三类模型都在 1/8 单胞上求解。[精算与边界条件](docs/arrayeq使用说明/fem.md)说明对称面、网格加密和收敛检查。

## 从源码构建

使用 Rust 1.88+、Cargo 和对应平台的链接器。Windows MSVC 工具链需要 Visual Studio C++ 构建工具。第一次构建时 Cargo 会按 `Cargo.lock` 获取依赖。

```text
cargo build --release --locked
cargo run --release --locked -- examples/tsv.json
cargo run --release --locked -- examples/bga.json -o out/bga.json
cargo test --release --locked
cargo test --release --locked --test fem -- --nocapture
cargo test --release --locked --test fem -- --ignored --nocapture
cargo test --release --locked --test cell -- --ignored --nocapture
```

最后两条命令分别运行 194 组独立 FEM 对照和小接触圆的三档网格收敛试验。

Windows x64 下用 [打包工具](tools/README.md) 可从源码重新生成 `release\arrayeq.exe` 和含源码、示例、文档的 ZIP 发布包。

## 项目结构

`src/` 包含 Rust 库和命令行入口，`tests/` 包含数值回归和端到端测试，`examples/` 提供 JSON 用法，[`cases/`](cases/README.md) 收录可复算的论文算例，`tools/` 放维护工具。`target/`、`out/` 和 `release/` 用于本机构建、运行和发布。

## 文档

[使用说明](docs/arrayeq使用说明/cli-interface.md) · [单胞 FEM](docs/arrayeq使用说明/fem.md) · [算法推导](docs/decisions/equivalence.md) · [验证与参考](docs/reference/README.md) · [文档索引](docs/README.md) · [协作规范](AGENTS.md)
