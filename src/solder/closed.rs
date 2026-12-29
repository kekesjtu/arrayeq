//! 无矩阵的截球闭式近似。系数取自薄层级数、相切球链的多极矩和方阵晶格和。
//! 端点间的插值及邻列耦合为近似。推导和误差见 docs/reference/solder-closed.md。

mod moments;
mod square;

use super::{ZETA3, isolated};
use crate::geometry::Geometry;
use crate::material::Phases;
use anyhow::{Result, ensure};
use moments::CHAIN;
use std::f64::consts::{PI, SQRT_2};

const ZETA5: f64 = 1.03692775514337;
const LEADING: f64 = 2.0 * ZETA3 / (PI * PI * PI);

const fn binomial(n: usize, k: usize) -> f64 {
    let mut v = 1.0;
    let mut i = 1;
    while i <= k {
        v *= (n + 1 - i) as f64 / i as f64;
        i += 1;
    }
    v
}

/// 单列的厚向弱反差矩。首两项来自薄层展开，t=1 由球链偶极和给出。
fn single(t: f64) -> f64 {
    const NEXT: f64 = -1.5 * LEADING + 145.0 * ZETA5 / (4.0 * PI * PI * PI * PI * PI);
    const LIMIT: f64 = (2.0 - ZETA3) / 9.0;
    t.powi(3) * (LEADING + t * t * (NEXT + t * t * (LIMIT - LEADING - NEXT)))
}

/// 相邻列的首个轴向 Fourier 模式。圆截面矩用两端值及导数构成三次 Hermite 插值，
/// 传播因子用 K₀ 的大参数展开。所有指数的自变量均非正。
fn neighbors(d: f64, t: f64) -> f64 {
    let slope = (25.0 / 8.0 - PI * PI / 2.0) / PI;
    let end = SQRT_2 * PI.powi(3) * (-PI).exp() / 3.0;
    let derivative = (PI - 3.5) * end;
    let amplitude = hermite(t, 1.0, slope, end, derivative);
    let shell = |distance: f64| {
        let q = d / distance;
        let w = t * q / PI;
        q.sqrt()
            * (-2.0 * PI * (q.recip() - 1.0) / t).exp()
            * (1.0 - w / 16.0 + 9.0 * w * w / 512.0)
    };
    let sum = shell(1.0) + shell(SQRT_2) + shell(2.0) + 2.0 * shell(5.0_f64.sqrt());
    4.0 * t.powi(3) * t.sqrt() * (amplitude / (PI * PI)).powi(2) * sum
}

fn hermite(t: f64, y0: f64, slope0: f64, y1: f64, slope1: f64) -> f64 {
    let c2 = 3.0 * (y1 - y0) - 2.0 * slope0 - slope1;
    let c3 = slope1 + slope0 - 2.0 * (y1 - y0);
    y0 + t * (slope0 + t * (c2 + t * c3))
}

/// 单列面内偶极的高阶修正。Q、A 及导数由球链极限的加权多极和计算。
fn transverse(t: f64, beta: f64) -> f64 {
    let den = 1.0 + CHAIN.shift * beta;
    let limit = CHAIN.transverse / den;
    let derivative = (CHAIN.transverse_slope - CHAIN.shift_slope * beta * limit) / den;
    t.powi(3)
        * hermite(
            t,
            LEADING,
            -(5.0 + beta) / 90.0,
            limit,
            derivative - 3.0 * limit,
        )
}

/// 有限基体修正。在绝热通道外保留连续谱的弱反差矩和小接触圆的对数项。
fn axial(t: f64, m: f64, h: f64, side: f64, lambda: f64) -> f64 {
    const SLOPE: f64 = 1.0 / (30.0 * LEADING);
    const V_THIN: f64 = (5.0 / 3.0 - 67.0 * ZETA5 / (4.0 * PI * PI * ZETA3) - SLOPE * SLOPE) / 4.0;
    let ball = isolated(t);
    let r = m - ball;
    if r <= f64::EPSILON {
        return m;
    }
    let c = ((1.0 - t) * (1.0 + t)).sqrt();
    let u = 1.0 - lambda;
    let x = h / r;
    let variance = V_THIN * t * t / (1.0 - (1.0 - V_THIN / CHAIN.variance) * t * t);
    let a = r * variance / (4.0 * x * x);
    let b = c / (1.0 + c) + CHAIN.first * t * t * lambda / (lambda + CHAIN.second * u);
    let screening = 1.0 + (1.0 - c) * u * x / (lambda + u * x);
    let y = (x + side / (r * screening)).recip() + 4.0 * (a * u / (lambda + b * u)).ln_1p() / r;
    ball + r * (lambda * y) / (lambda * y + u)
}

pub(crate) fn conductivity(g: Geometry, phases: Phases) -> Result<(f64, f64)> {
    let ks = phases.metal.k_w_mk;
    let kb = phases.base.k_w_mk;
    if ks == kb {
        return Ok((kb, kb));
    }
    let (d, t) = (g.outer_ratio, g.aspect);
    let lambda = kb / ks;
    let beta = (1.0 - lambda) / (1.0 + lambda);
    let m = 1.0 - t * t / 3.0;
    let f0 = g.peak_fraction();
    let h = single(t);
    let side = neighbors(d, t);
    let p = beta * ((h + side) / m + beta * transverse(t, beta));
    let dipole = 2.0 * beta * f0 * m / (1.0 - beta * f0 * m - p);

    // 高次反射按球面法向的均方投影估计焊料内的横向扩散阻抗。
    let impedance = (m / (2.0 - m)).sqrt();
    let reflected = (1.0 - lambda * impedance) / (1.0 + lambda * impedance);
    let higher = square::excess(d, t, reflected);
    let x = dipole * (1.0 + (beta / reflected).powi(2) * higher);
    let z = axial(t, m, h, side, lambda);
    ensure!(
        x.is_finite() && x >= 0.0 && z >= 0.0 && z <= m,
        "closed 截球近似超出物理范围，请检查几何和材料反差"
    );
    Ok((kb * (1.0 + x), kb + (ks - kb) * f0 * z))
}
