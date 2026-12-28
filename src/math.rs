//! 无量纲热导率混合和固定阶数值积分。

use std::f64::consts::FRAC_PI_2;

use crate::material::Phases;

pub fn contrast(inner: f64, outer: f64) -> f64 {
    let scale = inner.max(outer);
    ((inner - outer) / scale) / (inner / scale + outer / scale)
}

/// 二维 MG。展开 1±βf，避免薄壳、高导热率反差时的相消。
pub fn mg(inner: f64, outer: f64, f: f64) -> f64 {
    if f == 0.0 || inner == outer {
        return outer;
    }
    if f == 1.0 {
        return inner;
    }
    let scale = inner.max(outer);
    let (a, b) = (inner / scale, outer / scale);
    outer * (((1.0 + f) * a + (1.0 - f) * b) / ((1.0 - f) * a + (1.0 + f) * b))
}

/// 16 点 Gauss–Legendre，成对使用正负节点。
pub fn gauss16(f: impl Fn(f64) -> f64, lo: f64, hi: f64) -> f64 {
    const NODES: [(f64, f64); 8] = [
        (0.09501250983763744, 0.1894506104550685),
        (0.2816035507792589, 0.1826034150449236),
        (0.45801677765722737, 0.16915651939500254),
        (0.6178762444026438, 0.14959598881657674),
        (0.755404408355003, 0.12462897125553387),
        (0.8656312023878318, 0.09515851168249278),
        (0.9445750230732326, 0.06225352393864789),
        (0.9894009349916499, 0.027152459411754096),
    ];
    let half = (hi - lo) * 0.5;
    let mid = lo + half;
    half * NODES
        .iter()
        .map(|&(x, w)| w * (f(mid - half * x) + f(mid + half * x)))
        .sum::<f64>()
}

// 串并联对照法在接触边缘可能有很薄的过渡区。只细分尚未收敛的区间。
pub fn integrate(f: impl Fn(f64) -> f64, end: f64) -> f64 {
    fn refine(f: &impl Fn(f64) -> f64, a: f64, b: f64, whole: f64, depth: u8) -> f64 {
        let mid = (a + b) * 0.5;
        let left = gauss16(f, a, mid);
        let right = gauss16(f, mid, b);
        let split = left + right;
        if (whole - split).abs() <= 1e-10 * split.abs() || !split.is_finite() || depth == 0 {
            return split;
        }
        refine(f, a, mid, left, depth - 1) + refine(f, mid, b, right, depth - 1)
    }
    refine(&f, 0.0, end, gauss16(&f, 0.0, end), 10)
}

#[derive(Clone, Copy)]
pub enum Network {
    SeriesParallel,
    ParallelSeries,
    /// Li 式 (15–16) 按印刷式固定母球半径，积分范围仍按当前截面。
    Li {
        maximum: f64,
    },
}

/// 正方单胞上的横向弦长网络。以半节距为单位，从圆心积分至单胞边缘。
pub fn chord_network(phases: Phases, outer: f64, core: f64, network: Network) -> f64 {
    let (ka, kl, kb) = (phases.metal.k_w_mk, phases.liner.k_w_mk, phases.base.k_w_mk);
    let series_first = matches!(network, Network::SeriesParallel);
    let diameter = match network {
        Network::Li { maximum } => maximum,
        _ => outer,
    };
    let line = |y: f64| {
        let chord = |d: f64| ((d - y).max(0.0) * (d + y)).sqrt();
        let length = chord(diameter);
        let inside = if core == outer { length } else { chord(core) };
        let shell = length - inside;
        if series_first {
            (inside / ka + shell / kl + (1.0 - length) / kb).recip()
        } else {
            (inside * ka + shell * kl + (1.0 - length) * kb).recip()
        }
    };
    // 按芯/壳分界拆开积分。y = a + (b-a) sin θ 平滑圆弧端点。
    let interval = |a: f64, b: f64| {
        if b <= a {
            return 0.0;
        }
        (b - a)
            * integrate(
                |theta| line(a + (b - a) * theta.sin()) * theta.cos(),
                FRAC_PI_2,
            )
    };
    let center = interval(0.0, core) + interval(core, outer);
    if series_first {
        (1.0 - outer) * kb + center
    } else {
        ((1.0 - outer) / kb + center).recip()
    }
}
