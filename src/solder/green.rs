//! 满方阵截球 Green 函数近似。面内 X16 和厚向 G4 共享反差变量。
//! 全部系数由解析级数离线投影，运行时不读文件。见 docs/reference/solder-green.md。

mod axial;
mod coefficients;
mod lateral;
mod narrow;

use crate::geometry::Geometry;
use crate::material::Phases;
use anyhow::{Result, ensure};

#[derive(Clone, Copy)]
struct Contrast {
    lambda: f64,
    beta: f64,
    /// 直接算 1−β，保留高反差时的基体贡献。
    complement: f64,
    /// 两个方向共用的反差投影坐标 1−2√(1−β)。
    w: f64,
}

impl Contrast {
    fn new(lambda: f64) -> Self {
        let complement = 2.0 * lambda / (1.0 + lambda);
        Self {
            lambda,
            beta: (1.0 - lambda) / (1.0 + lambda),
            complement,
            w: 1.0 - 2.0 * complement.sqrt(),
        }
    }
}

pub(crate) fn conductivity(g: Geometry, p: Phases) -> Result<(f64, f64)> {
    let (ks, kb) = (p.metal.k_w_mk, p.base.k_w_mk);
    if ks == kb {
        return Ok((kb, kb));
    }
    let (t, d) = (g.aspect, g.outer_ratio);
    let m = 1.0 - t * t / 3.0;
    let f0 = g.peak_fraction();
    let f = f0 * m;
    let contrast = Contrast::new(kb / ks);
    let x = lateral::ratio(t, d, f, contrast);
    let z = axial::factor(t, d, m, contrast);

    // x = kx/kb，z = (kz−kb)/[(ks−kb)f₀]。按无量纲形式检查调和、算术界。
    let lambda = contrast.lambda;
    let inverse = 1.0 - (1.0 - lambda) * f;
    let tol = 64.0 * f64::EPSILON;
    ensure!(
        x.is_finite()
            && x * inverse >= 1.0 - tol
            && x * lambda <= lambda + (1.0 - lambda) * f + tol
            && z >= 0.0
            && z * inverse >= lambda * m - tol
            && z <= m + tol,
        "green 截球近似超出物理范围，请检查几何和材料反差"
    );
    Ok((kb * x, kb + (ks - kb) * f0 * z))
}
