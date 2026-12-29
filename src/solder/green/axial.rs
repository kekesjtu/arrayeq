//! 厚向 G4。单列先分离高反差贯通项，再加正方晶格的两高度、两角阶反射。

use super::Contrast;
use super::coefficients::{COUPLING, INTERNAL, LOCAL, REMAINDER, SHAPE, SQUARE};
use std::f64::consts::{PI, SQRT_2};

#[inline]
fn poly<const N: usize>(c: &[f64; N], x: f64) -> f64 {
    c[..N - 1].iter().rev().fold(c[N - 1], |v, a| v * x + a)
}

#[inline]
fn line<const N: usize, const W: usize>(c: &[[f64; W]; N], x: f64) -> [f64; W] {
    let mut v = c[N - 1];
    for row in c[..N - 1].iter().rev() {
        for k in 0..W {
            v[k] = v[k] * x + row[k];
        }
    }
    v
}

#[inline]
fn field<const N: usize, const M: usize, const W: usize>(
    c: &[[[f64; W]; M]; N],
    x: f64,
    y: f64,
) -> [f64; W] {
    // 先沿第一维做 Horner，每次同时处理 M×W 个同阶分量。
    let mut v = c[N - 1];
    for row in c[..N - 1].iter().rev() {
        for j in 0..M {
            for k in 0..W {
                v[j][k] = v[j][k] * x + row[j][k];
            }
        }
    }
    line(&v, y)
}

/// 对称二阶块的 (11,12,22) 三个分量。
#[derive(Clone, Copy)]
struct Pair(f64, f64, f64);

impl Pair {
    fn det(self) -> f64 {
        self.0 * self.2 - self.1 * self.1
    }

    /// (I+AB)⁻¹A 的伴随式，不要求 A 可逆。
    fn screened(self, b: Self) -> Self {
        let a = self;
        let det = a.det();
        let inv = (1.0 + a.0 * b.0 + 2.0 * a.1 * b.1 + a.2 * b.2 + det * b.det()).recip();
        Self(
            (a.0 + det * b.2) * inv,
            (a.1 - det * b.1) * inv,
            (a.2 + det * b.0) * inv,
        )
    }

    fn energy(self, q: [f64; 2]) -> f64 {
        q[0] * (q[0] * self.0 + 2.0 * q[1] * self.1) + q[1] * q[1] * self.2
    }
}

/// 高度谐波 n 的传播块，ξ=td/n。根号 2 来自非零角阶的归一化。
fn transfer(xi: f64, factor: f64) -> Pair {
    let [s0, s4, s8] = line(&SQUARE, 2.0 * xi - 1.0);
    Pair(factor * s0, factor * SQRT_2 * s4, factor * (s0 + s8))
}

fn square(t: f64, d: f64, u: f64, v: f64, material: Contrast) -> f64 {
    let td = t * d;
    let decay = (2.0 * PI) * (1.0 - d);
    // 首个传播指数小于 exp(−40)，同时避免极稀或极薄时除以零。
    if decay > 40.0 * td {
        return 0.0;
    }
    let e = (-decay / td).exp();
    let scale = td.sqrt() * e / (4.0 * PI * PI);
    let a = transfer(td, scale);
    let b = transfer(0.5 * td, scale * e / (2.0 * SQRT_2));
    let q = field(&COUPLING, 2.0 * v - 1.0, material.w);
    let x = field(&INTERNAL, 2.0 * u - 1.0, material.w);
    let h = 2.0 * material.beta;
    // 分别消去角阶 4 和角阶 0 的两个高度分量。
    let y = Pair(h * x[3], h * x[4], h * x[5]).screened(Pair(a.2, 0.0, b.2));
    let reduced = Pair(
        a.0 - a.1 * a.1 * y.0,
        -a.1 * b.1 * y.1,
        b.0 - b.1 * b.1 * y.2,
    );
    reduced
        .screened(Pair(h * x[0], h * x[1], h * x[2]))
        .energy(q)
}

/// 同时求贯通项 G 与余量 m−G，避免薄层减法相消。
fn through(t: f64, c: f64, m: f64, u: f64) -> (f64, f64) {
    let p = poly(&SHAPE, 2.0 * u - 1.0) - (0.25 * m) * c * c.ln();
    let k = t.powi(3) * p;
    let factor = m / (c + k);
    (c * factor, k * factor)
}

/// 将单列对数奇性加回光滑余项，再减去方阵传播。
fn correction(t: f64, d: f64, c: f64, u: f64, material: Contrast) -> f64 {
    let lambda = material.lambda;
    let v = 1.0 - (1.0 - u).sqrt();
    let [smooth] = field(&REMAINDER, 2.0 * v - 1.0, 2.0 * lambda.sqrt().sqrt() - 1.0);
    let s = c / (c + PI * lambda);
    let edge = s * s * poly(&LOCAL, 2.0 * s - 1.0) - (lambda + c / PI).ln();
    t.powi(4) * (smooth + 2.0 * edge) - 2.0 * t.powi(3) * square(t, d, u, v, material)
}

/// 接触内解坐标 4b I(λ/b)，b=πG/4。小 s 处用对数展开，前两项已解析相消。
fn contact(g: f64, lambda: f64) -> f64 {
    let s = g / (g + 4.0 * lambda);
    let regular = if s < 1.0 / 64.0 {
        poly(
            &[
                0.5,
                1.0 / 6.0,
                1.0 / 12.0,
                1.0 / 20.0,
                1.0 / 30.0,
                1.0 / 42.0,
                1.0 / 56.0,
            ],
            s,
        )
    } else {
        (s + (1.0 - s) * (-s).ln_1p()) / (s * s)
    };
    g * s * (regular + (1.0 - s) * poly(&LOCAL, 2.0 * s - 1.0))
}

pub(super) fn factor(t: f64, d: f64, m: f64, material: Contrast) -> f64 {
    let c = ((1.0 - t) * (1.0 + t)).sqrt();
    let u = t / (1.0 + c);
    let (g, rest) = through(t, c, m, u);
    let r = material.complement;
    let ce = (1.0 / 400.0_f64).min(material.lambda / PI);
    if c >= ce {
        return g + r * (rest + material.beta * correction(t, d, c, u, material));
    }

    // 端点插值 W=(Z−r m)/β，保留弱反差一阶项。此分支 λ>0，c=0 取 G=0。
    let te = ((1.0 - ce) * (1.0 + ce)).sqrt();
    let ue = te / (1.0 + ce);
    let ge = through(te, ce, 1.0 - te * te / 3.0, ue).0;
    let w0 = r * correction(1.0, d, 0.0, 1.0, material);
    let we = ge + r * correction(te, d, ce, ue, material);
    let weight = contact(g, material.lambda) / contact(ge, material.lambda);
    r * m + material.beta * (w0 + (we - w0) * weight)
}
