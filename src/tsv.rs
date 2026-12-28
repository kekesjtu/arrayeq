//! 直壁同心 TSV。芯、壳匹配后处理方阵相邻项，厚向在公共层直接并联。

use crate::geometry::Geometry;
use crate::material::Phases;
use crate::math::{contrast, mg};
use std::f64::consts::PI;

fn harmonic_k(g: Geometry, p: Phases, n: i32) -> f64 {
    mg(p.metal.k_w_mk, p.liner.k_w_mk, g.core_ratio.powi(2 * n))
}

pub fn coated_mg(g: Geometry, p: Phases) -> f64 {
    mg(harmonic_k(g, p, 1), p.base.k_w_mk, g.peak_fraction())
}

/// 正方阵列 Rayleigh 展开的 1、3、5、7 阶截断。晶格和与材料无关。
pub fn multipole(g: Geometry, p: Phases) -> f64 {
    const S4: f64 = 3.1512120021538976;
    const S8: f64 = 4.2557730353651895;
    const S12: f64 = 3.93884901282797;
    let base = p.base.k_w_mk;
    let q = |n: i32| contrast(harmonic_k(g, p, n), base) * (g.outer_ratio * 0.5).powi(2 * n);
    let (q1, q3, q5, q7) = (q(1), q(3), q(5), q(7));
    // B_nm = q_n * C(n+m-1,n) * S_(n+m)。非四倍数阶的晶格和为零。
    let (b13, b17) = (3.0 * S4 * q1, 7.0 * S8 * q1);
    let (b31, b35) = (S4 * q3, 35.0 * S8 * q3);
    let (b53, b57) = (21.0 * S8 * q5, 462.0 * S12 * q5);
    let (b71, b75) = (S8 * q7, 330.0 * S12 * q7);
    // 按方阵对称性先消去三、七阶，再消去五阶，最终只需偶极系数。
    let v5 = (b53 * b31 + b57 * b71) / (1.0 - b53 * b35 - b57 * b75);
    let v1 = q1 / (1.0 - PI * q1 - b13 * (b31 + b35 * v5) - b17 * (b71 + b75 * v5));
    base * (1.0 + 2.0 * PI * v1)
}
