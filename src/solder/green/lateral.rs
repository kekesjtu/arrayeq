//! 面内 X16。先消去零高度偶极的直接返回，只投影剩余的标量响应。

use super::coefficients::{A, P16, SCALE};
use super::{Contrast, narrow};

fn series(x: f64, y: f64, z: f64) -> f64 {
    const DEGREE: usize = 16;
    // x 降幂，各行按 y,z 的总次数升序，行尾补零至 4 的倍数。
    const fn triangle(n: usize) -> usize {
        n * (n + 1) / 2
    }
    const WIDTH: usize = triangle(DEGREE + 1).next_multiple_of(4);
    let mut work = [0.0; WIDTH];
    let mut yz = [0.0; DEGREE + 1];

    // 17 个三角块的长度不同。展开层数，让编译器识别固定长度并向量化内层。
    macro_rules! horner {
        ($($m:literal),+) => {{
            let mut offset = 0;
            $({
                const N: usize = triangle($m + 1).next_multiple_of(4);
                for (acc, coeff) in work[..N].iter_mut().zip(&P16[offset..offset + N]) {
                    *acc = *acc * x + coeff;
                }
                offset += N;
            })+
            debug_assert_eq!(offset, P16.len());
            // x 已消去，沿 z 降幂，每次同时计算一行的全部 y 系数。
            $({
                const M: usize = DEGREE - $m;
                const START: usize = triangle(M);
                for (acc, coeff) in yz[..=M].iter_mut().zip(&work[START..=START + M]) {
                    *acc = *acc * z + coeff;
                }
            })+
        }};
    }
    horner!(0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16);
    yz.into_iter().rev().fold(0.0, |a, b| a * y + b)
}

fn regular(t: f64, gap: f64, f: f64, material: Contrast) -> f64 {
    let y = SCALE * (1.0 - gap.sqrt()) - 1.0;
    let v = series(2.0 * t - 1.0, y, material.w);
    let beta = material.beta;
    1.0 + 2.0 * beta * f / (1.0 - beta * (f + v))
}

pub(super) fn ratio(t: f64, d: f64, f: f64, material: Contrast) -> f64 {
    // 两种投影在 a* < √(1−d²)/d < a₄ 内作零端斜率衔接。
    const D_MAX: f64 = 0.997;
    let gap = ((1.0 - d) * (1.0 + d)).sqrt();
    if gap >= A[4] * d {
        return regular(t, gap, f, material);
    }
    let a = gap / d;
    let dense = narrow::ratio(t, a, material);
    if d >= D_MAX {
        return dense;
    }
    let start = ((1.0 - D_MAX) * (1.0 + D_MAX)).sqrt() / D_MAX;
    let weight = narrow::step((a - start) / (A[4] - start));
    dense + (regular(t, gap, f, material) - dense) * weight
}
