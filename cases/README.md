# 可复算的整层案例

在项目根目录使用 `cargo run --release --locked -- cases/rao-tsv/config.json`，或用发布包中的 `release\arrayeq.exe` 指定同一配置。下面按显示精度列出默认结果，满方阵 TSV 用 `multipole`，C4 和 BGA 用 [`green`](../docs/reference/solder-green.md)。导热率均为 W/(m·K)。

| 算例 | 关键几何，µm | 面内 | 厚向 | 对比口径 |
| --- | --- | ---: | ---: | --- |
| [Rao TSV](rao-tsv/config.json) | 铜芯直径 16，单侧衬层 1，节距 40 | 114.36634 | 175.20245 | 直壁贯通，端面等温 |
| [Li 第一层](li-c4/config.json) | 最大径 90，节距 200，层高 70 | 0.26236 | 5.60706 | Sn63Pb37 和论文底填 |
| [Fan PBGA](fan-bga/config.json) | 最大径 800，节距 1500，层高 580 | 0.03871 | 8.29171 | 焊后几何，使用 Sn63Pb37 和静止空气近似 |

焊点案例均省略 `method`。显式选择 `"green"` 得到相同结果。若需要复现原默认算法或改用小矩阵近似，可在同一几何下运行 [`closed`](../examples/c4_closed.json) 或 [`compact`](../examples/c4_compact.json) 的 Li 示例。

在 Li 案例的输入对象中加入 `"method": "li2022"`，可得到印刷公式的面内 0.33231、厚向 6.24778。默认材料和论文材料不同，切勿把材料差异计入算法误差。单胞 FEM 与论文数据的具体来源见[验证说明](../docs/reference/README.md)。

## 在相同参数上精算

给上述配置加入 `"method": "fem"`，其余参数保持不变。下面取内置默认网格 6，面内和厚向分别采用两端等温、其余各面绝热。密度和质量比热与快速算法相同。

| 算例 | `kx = ky` | `kz` |
| --- | ---: | ---: |
| Rao TSV | 114.366904 | 175.202371 |
| Li 第一层 | 0.262366 | 5.607744 |
| Fan PBGA | 0.038710 | 8.292367 |

[C4 精算示例](../examples/c4_fem.json)进一步选用网格 8，并开启 0.5% 变化检查，结果与上表略有差别。
