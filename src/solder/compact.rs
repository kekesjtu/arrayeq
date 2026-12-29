//! 截球界面降阶。两个方向仅在界面上耦合，局部项先消元。
//! 见 docs/reference/solder-compact.md。所有分解均不超过五阶。

mod axial;
mod lateral;

use crate::geometry::Geometry;
use crate::material::Phases;
use anyhow::{Result, ensure};

// [0,1] 上的 Gauss–Legendre 求积。三点用于方形外壁的角度，八点用于子午截面。
const GL3: [(f64, f64); 3] = [
    (0.1127016653792583, 5.0 / 18.0),
    (0.5, 4.0 / 9.0),
    (0.8872983346207417, 5.0 / 18.0),
];

const GL8: [(f64, f64); 8] = [
    (0.019855071751231884, 0.05061426814518813),
    (0.10166676129318664, 0.11119051722668724),
    (0.2372337950418355, 0.15685332293894364),
    (0.4082826787521751, 0.181341891689181),
    (0.591717321247825, 0.181341891689181),
    (0.7627662049581645, 0.15685332293894364),
    (0.8983332387068134, 0.11119051722668724),
    (0.9801449282487681, 0.05061426814518813),
];

type Matrix<const N: usize> = [[f64; N]; N];

#[inline]
fn dot<const N: usize>(x: [f64; N], y: [f64; N]) -> f64 {
    (0..N).map(|i| x[i] * y[i]).sum()
}

/// 只使用对称矩阵下三角。原位作 Cholesky 分解，失去正定性时显式报错。
fn factor<const N: usize>(mut a: Matrix<N>) -> Result<Matrix<N>> {
    for i in 0..N {
        for j in 0..=i {
            let mut value = a[i][j];
            for k in 0..j {
                value -= a[i][k] * a[j][k];
            }
            a[i][j] = if i == j {
                ensure!(
                    value.is_finite() && value > 0.0,
                    "compact 能量矩阵失去正定性，请检查截球尺寸和材料反差"
                );
                value.sqrt()
            } else {
                value / a[j][j]
            };
        }
    }
    Ok(a)
}

/// 只需求逆二次型，两个向量分别前代后取内积即可。
fn forward<const N: usize>(l: &Matrix<N>, mut v: [f64; N]) -> [f64; N] {
    for i in 0..N {
        for j in 0..i {
            v[i] -= l[i][j] * v[j];
        }
        v[i] /= l[i][i];
    }
    v
}

/// 每个材料区的界面模式与五个内部模式。局部 Schur 补 A - B C⁻¹ Bᵀ。
struct Region<const N: usize> {
    trace: Matrix<N>,
    cross: [[f64; 5]; N],
    local: Matrix<5>,
}

impl<const N: usize> Region<N> {
    fn new() -> Self {
        Self {
            trace: [[0.0; N]; N],
            cross: [[0.0; 5]; N],
            local: [[0.0; 5]; 5],
        }
    }

    #[inline]
    fn add<const D: usize>(&mut self, trace: [[f64; D]; N], local: [[f64; D]; 5], weight: f64) {
        for (i, a) in trace.iter().enumerate() {
            for (j, b) in trace[..=i].iter().enumerate() {
                self.trace[i][j] += weight * dot(*a, *b);
            }
            for (j, b) in local.iter().enumerate() {
                self.cross[i][j] += weight * dot(*a, *b);
            }
        }
        for (i, a) in local.iter().enumerate() {
            for (j, b) in local[..=i].iter().enumerate() {
                self.local[i][j] += weight * dot(*a, *b);
            }
        }
    }

    fn condense(mut self) -> Result<Matrix<N>> {
        let l = factor(self.local)?;
        let rows = self.cross.map(|v| forward(&l, v));
        for i in 0..N {
            for j in 0..=i {
                self.trace[i][j] -= dot(rows[i], rows[j]);
            }
        }
        Ok(self.trace)
    }
}

pub(crate) fn conductivity(g: Geometry, phases: Phases) -> Result<(f64, f64)> {
    let ks = phases.metal.k_w_mk;
    let kb = phases.base.k_w_mk;
    if ks == kb {
        return Ok((kb, kb));
    }
    let lambda = kb / ks;
    let x = lateral::relative(g.outer_ratio, g.aspect, lambda)?;
    let z = axial::fraction(g.outer_ratio, g.aspect, lambda)?;
    Ok((kb * x, kb + (ks - kb) * g.peak_fraction() * z))
}
