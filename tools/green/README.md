# 从 Green 级数重建系数

[模型与推导](../../docs/reference/solder-green.md) · [取点和截断](../../docs/reference/solder-green/projection.md) · [生产系数](../../src/solder/green/coefficients.rs)

## 用途和依赖

`generate.py` 提供可复算的离线制表过程。输入由几何区间、反差投影节点和固定截断阶数确定，不读单胞夹具、FEM、现有系数或材料预设。输出一个 Rust 源文件。日常编译和运行不执行本工具。

制表使用 Python、NumPy 和 SciPy。项目重建环境为 Python 3.13.18、NumPy 2.5.5、SciPy 1.18.1。没有向 Cargo 添加依赖。以下命令从项目根目录的 PowerShell 执行。`-B` 避免在工具目录写 Python 字节码。

```powershell
$env:OPENBLAS_NUM_THREADS = '1'
$env:MKL_NUM_THREADS = '1'
$env:OMP_NUM_THREADS = '1'
$dir = '.scratch/' + (Get-Date -Format 'yyyy-MM-dd') + '-green-tables'
python -B -X utf8 tools/green/generate.py --jobs 2 "$dir/coefficients.rs"
```

第一个位置参数为输出路径。程序创建所需父目录并在制表完成后写入。`--jobs` 默认为 1，仅控制面内制表进程数。推荐每个进程使用一个 BLAS 线程，窄隙高阶运算会暂存模态块，内存较小时保留串行。一次完整的双进程制表在 Ryzen 9 7940H 上约需两分钟。不同的 BLAS 或数学库可能改变末位。

如需更新正式系数，在审阅新的求积和投影规则后执行以下操作。不要手改表内数值。判据是物性、连续解区间及高阶参考的偏差。

```powershell
Copy-Item -LiteralPath "$dir/coefficients.rs" -Destination src/solder/green/coefficients.rs
cargo test --release --locked --test green
cargo test --release --locked --test fem -- --nocapture
cargo bench --locked --bench solder -- --all-cases --no-fem
cargo bench --locked --bench solder -- --green-limits
```

## 生成过程

| 文件 | 职责 |
| --- | --- |
| [meridian.py](meridian.py) | 生成球带半径、分片坐标、Gauss 权与方格对称类 |
| [axial.py](axial.py) | 奇反射核、反射矩、极小接触圆的衰减重排 |
| [rings.py](rings.py) | 偶反射柱层的奇角阶环核、近场积式求积和远镜像尾项 |
| [lattice.py](lattice.py) | 面内零模 Eisenstein 递推、非零模 Bessel 平移与标量共轭梯度求积 |
| [lateral.py](lateral.py) | X16 常规点和窄隙参考面上的模态数、求积密度、高角阶球谐加速 |
| [projection.py](projection.py) | 接触积分、X16 端点约束、G4 余量分离、正交投影与幂基变换 |
| [generate.py](generate.py) | 生成全部节点，分层计算，按 Rust 求值顺序输出 |

## 单独复核面内窄隙

[独立测试](../../tests/green.rs)的窄隙参考值来自高阶晶格和。下例复核第一组与极薄极密组。每行先按该批最小间隙生成足够多的高度和角阶，再按目标间隙截断。因此若要复现相同离散结果，应传入整组间隙。`dense` 返回 $k_x/k_b$，形状为间隙数乘反差数。

```powershell
@'
import sys
sys.path.insert(0, "tools/green")
import numpy as np
from lateral import dense

regular = np.array([.017,.02,.023,.032,.048,.059,.076,.082,.097])
smaller = np.array([.0075,.009,.011,.014,.017])
for t, gap, lam, gaps, ref in [
    (.7, .076, .04, regular, 1),
    (.036, .0075, .008, smaller, 0),
]:
    beta = np.array([(1-lam)/(1+lam)])
    result = dense(t, gaps, beta, ref)
    print(t, gap, lam, result[list(gaps).index(gap), 0])
'@ | python -B -X utf8 -
```

其余点同理。测试中间隙大于等于 0.02 的点用 `regular` 与 `ref=1`，更小的点用 `smaller` 与 `ref=0`。这类参考独立于有限参数投影，仍共享同一 Green 理论。厚向的[独立能量区间](../../docs/reference/solder-green/bounds.md)则使用试温、守恒试流和有理积分，制表程序不参与区间计算。
