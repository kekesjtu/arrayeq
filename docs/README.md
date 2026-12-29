# arrayeq 文档

| 文档 | 用途 |
| --- | --- |
| [快速开始](../README.md) | 运行示例，编译和测试 |
| [CLI 与 JSON 输入输出](arrayeq使用说明/cli-interface.md) | 字段、单位、材料预设、算法选择与错误 |
| [单胞 FEM](arrayeq使用说明/fem.md) | 理解 1/8 单胞的对称边界、加密网格、检查收敛和调用 Rust 接口 |
| [算法原理与适用边界](decisions/equivalence.md) | 从尺寸和材料计算五项物性 |
| [验证与参考资料](reference/README.md) | 对照数值、验证条件和原论文 |
| [焊点精度与耗时](reference/solder-reduction.md) | 在 550 组 C4、BGA 上比较 `closed`、`compact` 和三档 FEM，含 30 组留出数据 |
| [截球闭式近似](reference/solder-closed.md) | 满方阵焊点默认算法 `closed` 的主公式、有限级数和插值假设 |
| [闭式系数推导](reference/solder-moments.md) | 从薄层极限、相切球链与晶格求和计算各系数 |
| [截球小矩阵模型](reference/solder-compact.md) | `compact` 的局部消元与两种方法共用的绝热形状因子 |
| [单胞回归夹具](../tests/fixtures/README.md) | 复用同一几何和材料，对照等效层与显式 FEM |
| [Windows 打包](../tools/README.md) | 重新生成可执行文件和交付包 |
| [项目需求](requirements.md) | 范围与验收标准 |
| [项目架构](architecture.md) | Rust 模块分工与数据流 |
| [项目决策](decisions/README.md) | 选型依据 |
