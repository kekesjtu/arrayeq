//! 上下等大接触圆的截球。u 为距中面到端面的归一化高度。

use crate::geometry::Geometry;
use crate::material::Phases;
use crate::math::{Network, chord_network, contrast, gauss16, integrate};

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
