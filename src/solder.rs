//! 上下等大接触圆的截球。u 为距中面到端面的归一化高度。

pub(crate) mod closed;
pub(crate) mod compact;
pub(crate) mod green;

use crate::geometry::Geometry;
use crate::material::Phases;
use crate::math::{Network, chord_network, contrast, gauss16, integrate};
use std::f64::consts::{FRAC_PI_4, PI};

const ZETA3: f64 = 1.2020569031595942;

/// 绝热侧壁截球的厚向形状因子。匹配薄层展开至 t⁴ 和小接触圆的扩散热阻。
/// 只与高径比有关，系数来自级数和两端渐近条件。
fn isolated(t: f64) -> f64 {
    const P0: f64 = 1.0 - FRAC_PI_4;
    const P2: f64 = 17.0 / 24.0 - FRAC_PI_4;
    const P3: f64 = 4.0 * ZETA3 / (PI * PI * PI);
    const P4: f64 = 107.0 / 180.0 - FRAC_PI_4;
    let c = ((1.0 - t) * (1.0 + t)).sqrt();
    let regular = P0 + t * t * (P2 + P3 * t / (1.0 - P4 / P3 * t));
    (FRAC_PI_4 / c - 0.25 * c.ln() + c * regular).recip()
}

fn atanh_over_x(x: f64) -> f64 {
    if x == 0.0 { 1.0 } else { x.atanh() / x }
}

/// (收缩通量下界, 等温切片上界)。适用于 ks>=kb，截球两端各自等温。
pub fn axial_bounds(g: Geometry, p: Phases) -> (f64, f64) {
    let t = g.aspect;
    let kb = p.base.k_w_mk;
    let extra = (p.metal.k_w_mk - kb) * g.peak_fraction();
    let k0 = kb + extra;
    let x = t * (extra / k0).sqrt();
    let upper = k0 / atanh_over_x(x);
    let resistance = 0.75 * atanh_over_x(t) + 0.25 / ((1.0 - t) * (1.0 + t));
    let lower = kb + extra / resistance;
    (lower, upper)
}

pub fn rayleigh(g: Geometry, p: Phases) -> f64 {
    let kb = p.base.k_w_mk;
    let beta = contrast(p.metal.k_w_mk, kb);
    gauss16(
        |u| {
            let f = g.peak_fraction() * (1.0 - (u * g.aspect).powi(2));
            let f4 = f.powi(4);
            let den = 1.0 - beta * f - beta * beta * f4 * (0.3058 + 0.0134 * f4);
            kb * (1.0 + 2.0 * beta * f / den)
        },
        0.0,
        1.0,
    )
}

/// 每片用二维 MG 计算，再对高度作算术平均得到的解析式。
pub fn sliced_mg(g: Geometry, p: Phases) -> f64 {
    let kb = p.base.k_w_mk;
    let b = contrast(p.metal.k_w_mk, kb) * g.peak_fraction();
    let y = g.aspect * (b / (1.0 - b)).sqrt();
    let scale = if y == 0.0 { 1.0 } else { y.atan() / y };
    kb * (2.0 * scale / (1.0 - b) - 1.0)
}

pub fn network(g: Geometry, p: Phases, order: Network) -> f64 {
    integrate(
        |u| {
            let d = g.outer_ratio * (1.0 - (u * g.aspect).powi(2)).sqrt();
            chord_network(p, d, d, order)
        },
        1.0,
    )
}
