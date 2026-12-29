//! X16 的窄隙延拓。a=√(1−d²)/d 是横向间隙参数，与上下接触圆半径无关。

use super::Contrast;
use super::coefficients::{A, EDGE, QT};
use std::f64::consts::{FRAC_PI_4, LN_2, PI};

pub(super) fn step(x: f64) -> f64 {
    let u = x.clamp(0.0, 1.0);
    u * u * (3.0 - 2.0 * u)
}

fn interpolate(x: &[f64; 6], y: &[f64; 6], z: f64) -> f64 {
    // 先减去常数，弱反差一阶项与材料和几何坐标无关。
    let mut value = y[0];
    for i in 1..6 {
        let mut w = y[i] - y[0];
        for j in 0..6 {
            if j != i {
                w *= (z - x[j]) / (x[i] - x[j]);
            }
        }
        value += w;
    }
    value
}

struct Basis {
    height: [f64; 26],
    change: [f64; 26],
    material: Contrast,
    area: f64,
}

struct Anchor {
    /// (1/K(λ)−1)(1+aᵢ²)。
    inverse: f64,
    /// K(0)。
    ideal: f64,
    /// K(λ)−K(0)，以解析差值计算。
    delta: f64,
}

impl Basis {
    fn new(t: f64, material: Contrast) -> Self {
        let x = 2.0 * t / (QT + (1.0 - QT) * t) - 1.0;
        let mut height = [1.0; 26];
        height[1] = x;
        // 用 Tⱼ(w)−1 的递推，避免高反差处将两个几乎相同的面内值相减。
        let mut change = [0.0; 26];
        change[1] = -2.0 * material.complement.sqrt();
        for j in 2..26 {
            height[j] = 2.0 * x * height[j - 1] - height[j - 2];
            change[j] = 2.0 * material.w * change[j - 1] - change[j - 2] + 2.0 * change[1];
        }
        Self {
            height,
            change,
            material,
            area: FRAC_PI_4 * (1.0 - t * t / 3.0),
        }
    }

    fn at(&self, i: usize) -> Anchor {
        let mut row = [0.0; 26];
        for (coeff, p) in EDGE[i].iter().zip(self.height) {
            for (w, c) in row.iter_mut().zip(coeff) {
                *w += p * c;
            }
        }
        let v0 = row.iter().sum::<f64>();
        let dv = row.iter().zip(self.change).map(|(a, b)| a * b).sum::<f64>();
        let f = self.area / (1.0 + A[i] * A[i]);
        let beta = self.material.beta;
        let den = 1.0 - beta * (f + v0 + dv);
        let ideal_den = 1.0 - f - v0;
        Anchor {
            inverse: -2.0 * beta * self.area / (1.0 + beta * (f - v0 - dv)),
            ideal: 1.0 + 2.0 * f / ideal_den,
            delta: 2.0 * f * (beta * dv - self.material.complement) / (den * ideal_den),
        }
    }
}

/// ψ(1/2+r)−ψ(1/2)。平移八步，用 Euler–Maclaurin 至 B₁₆。
fn psi(r: f64) -> f64 {
    if r < 1.0 / 65536.0 {
        // 半整数点 Taylor 展开。避免与 ψ(1/2) 的常数相消。
        return r * (PI * PI / 2.0 + r * (-7.0 * super::super::ZETA3 + r * PI.powi(4) / 6.0));
    }
    let x = 0.5 + r;
    let y = x + 8.0;
    let z = 1.0 / (y * y);
    let mut p = 3617.0 / 8160.0;
    p = p * z - 1.0 / 12.0;
    p = p * z + 691.0 / 32760.0;
    p = p * z - 1.0 / 132.0;
    p = p * z + 1.0 / 240.0;
    p = p * z - 1.0 / 252.0;
    p = p * z + 1.0 / 120.0;
    p = p * z - 1.0 / 12.0;
    // −ψ(1/2) = γ + 2 log 2。
    let mut value = y.ln() + 1.9635100260214235 - 0.5 / y + p * z;
    for j in 0..8 {
        value -= 1.0 / (x + f64::from(j));
    }
    value
}

fn asinhc(x: f64) -> f64 {
    if x < 1e-8 { 1.0 } else { x.asinh() / x }
}

/// 窄隙主项 W 的倒数。
fn resistance(t: f64, scale: f64) -> f64 {
    scale / (PI * asinhc(t / scale))
}

/// R−S，S=1/W。h² 用窄隙参数的平方加上高度坐标的均方。
fn local_shift(t: f64, a: f64, lambda: f64, s: f64) -> f64 {
    let h = (a * a + t * t / 3.0).sqrt();
    let x = psi(lambda / h);
    let log = x - psi(0.5 + lambda / h) + 2.0 * LN_2 - (PI * s).ln();
    (2.0 * lambda * log - h * x.exp_m1()) / PI
}

/// K 与理想导体相差 delta 时，1/(K−C) 相对 S₀ 的变化量。
fn inverse_shift(delta: f64, s0: f64) -> f64 {
    -delta * s0 * s0 / (1.0 + delta * s0)
}

/// S−S₀。asinh(u)−asinh(v) = asinh(v b)，有理化 b 避免高反差相消。
fn resistance_shift(u: f64, q: f64, s0: f64, s: f64, a: f64) -> f64 {
    let e = q.exp();
    let v = u / e;
    let b = (2.0 * q).exp_m1() / (e * (1.0 + v * v).sqrt() + (1.0 + u * u).sqrt());
    s0 * s * PI * b * asinhc(v * b) / (a * e)
}

fn scale(a: f64, lambda: f64) -> f64 {
    a * psi(lambda / a).exp()
}

/// t=0 时局部阻抗 R₂ 相对理想导体 a/π 的增量。
fn disk_shift(a: f64, lambda: f64) -> f64 {
    2.0 * lambda / PI * (2.0 * LN_2 - psi(0.5 + lambda / a) - a.ln())
}

/// 层高、横向间隙和基体导热率同时趋小时，固定 t/a 和 λ/a 匹配两个参考面。
fn matching(t: f64, a: f64, material: Contrast) -> f64 {
    let lambda = material.lambda;
    let disk = Basis::new(0.0, material);
    let coord = |x| (scale(x, lambda) / PI).sqrt();
    let changes = std::array::from_fn(|i| {
        inverse_shift(disk.at(i).delta, A[i] / PI) - disk_shift(A[i], lambda)
    });
    let r = a / PI + disk_shift(a, lambda) + interpolate(&A.map(coord), &changes, coord(a));
    let mut shift = [0.0; 2];
    for i in 0..2 {
        let ratio = A[i] / a;
        let height = t * ratio;
        let scaled = Contrast::new(lambda * ratio);
        let column = Basis::new(height, scaled).at(i);
        let disk = Basis::new(0.0, scaled).at(i);
        let s = resistance(height, A[i]);
        let s0 = A[i] / PI;
        shift[i] = (s / (1.0 + s * column.delta) - s0 / (1.0 + s0 * disk.delta)) / ratio;
    }
    r + shift[0] + (shift[1] - shift[0]) * (a - A[0]) / (A[1] - A[0])
}

pub(super) fn ratio(t: f64, a: f64, material: Contrast) -> f64 {
    let lambda = material.lambda;
    let basis = Basis::new(t, material);
    let anchors: [Anchor; 6] = std::array::from_fn(|i| basis.at(i));
    let q = A.map(|x| psi(lambda / x));
    let si: [f64; 6] = std::array::from_fn(|i| resistance(t, A[i] * q[i].exp()));
    let s = resistance(t, scale(a, lambda));
    let finite = || {
        let y = std::array::from_fn(|i| anchors[i].inverse);
        let v = interpolate(&si.map(f64::recip), &y, s.recip());
        (1.0 + v / (1.0 + a * a)).recip()
    };
    if lambda >= A[0] {
        return finite();
    }

    let coord = |gap: f64| (gap * gap + lambda * lambda).sqrt();
    let s0 = A.map(|x| resistance(t, x));
    let background = std::array::from_fn(|i| anchors[i].ideal - s0[i].recip());
    let regular = interpolate(&A.map(coord), &background, coord(a));

    let weight = if a < A[0] {
        step(2.0 - lambda / a) * step(2.0 - 4.0 * t * A[1] / a)
    } else {
        0.0
    };
    let singular = || {
        // 1/(Kᵢ−Cᵢ)−Rᵢ 在 λ=0 精确抵消，先各自扣除 S₀。
        let y = std::array::from_fn(|i| {
            inverse_shift(anchors[i].delta, s0[i])
                - resistance_shift(t / A[i], q[i], s0[i], si[i], A[i])
                - local_shift(t, A[i], lambda, si[i])
        });
        let r = s + local_shift(t, a, lambda, s) + interpolate(&si.map(f64::sqrt), &y, s.sqrt());
        r.recip()
    };
    let high = regular + blend(singular, || matching(t, a, material).recip(), weight);
    blend(|| high, finite, step(2.0 * lambda / A[0] - 1.0))
}

/// 三次衔接权重在两端为常数，跳过权重为零的计算。
fn blend(left: impl FnOnce() -> f64, right: impl FnOnce() -> f64, weight: f64) -> f64 {
    if weight == 0.0 {
        return left();
    }
    if weight == 1.0 {
        return right();
    }
    let start = left();
    start + (right() - start) * weight
}
