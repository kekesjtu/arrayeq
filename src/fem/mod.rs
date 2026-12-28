//! 在镜面对称的方阵单胞上求解稳态导热方程。使用贴合材料界面的
//! 27 节点等参六面体。有限元仅求导热率，层质量及储热量仍用精确几何。

mod element;
mod mesh;
mod system;

use anyhow::{Context, Result, ensure};
use serde::Deserialize;

use crate::geometry::Geometry;
use crate::material::Phases;
use crate::{Config, LayerType, Method, Properties};
use system::Axis;

/// 可选单胞设置。只需 method=fem 即按默认值计算。
#[derive(Clone, Copy, Debug, Deserialize)]
#[serde(default, deny_unknown_fields)]
pub struct FemOptions {
    /// 特征网格分段数。每个单元沿各轴包含中点节点。
    pub mesh: usize,
    /// 若指定，还会计算较粗一级。两方向变化均须小于等于此值。
    pub relative_tolerance: Option<f64>,
}

impl Default for FemOptions {
    fn default() -> Self {
        Self {
            mesh: 6,
            relative_tolerance: None,
        }
    }
}

/// 在同一份配置上显式调用单胞 FEM。读取 `input.fem` 中的可选设置，
/// 本次调用强制选用 `Method::Fem`，保留调用方原配置以便比较。
///
/// ```
/// let config = arrayeq::parse(br#"{"type":"tsv","diameter_um":16,"liner_thickness_um":1,"pitch_um":40}"#)?;
/// let fast = arrayeq::equivalent(&config)?;
/// let cell = arrayeq::fem::solve(&config)?;
/// assert!((cell.kz / fast.kz - 1.0).abs() < 1e-5);
/// # Ok::<(), anyhow::Error>(())
/// ```
pub fn solve(input: &Config) -> Result<Properties> {
    let mut config = input.clone();
    config.method = Method::Fem;
    crate::equivalent(&config)
}

pub(crate) fn conductivity(input: &Config, g: Geometry, p: Phases) -> Result<(f64, f64)> {
    let options = input.fem.unwrap_or_default();
    let n = options.mesh;
    ensure!((2..=10).contains(&n), "fem.mesh 必须是 2 至 10 的整数");
    if let Some(tol) = options.relative_tolerance {
        ensure!(
            tol.is_finite() && tol > 0.0 && tol < 1.0,
            "fem.relative_tolerance 必须在 (0,1) 内"
        );
        ensure!(n >= 4, "启用网格收敛检查时 fem.mesh 至少为 4");
    }
    if g.outer_ratio == 0.0 {
        return Ok((p.base.k_w_mk, p.base.k_w_mk));
    }
    // 坐标以半节距为单位，八分之一单胞为 [0,1]² × [0,h]。
    // 贯通直柱在厚向等温时，面内解与 z 无关，轴向解关于 z 线性。
    // 因此可以用单位归一高度和一个二次单元，避免人为引入极端长宽比。
    let straight = input.kind == LayerType::Tsv;
    let h = if straight {
        1.0
    } else {
        g.aspect * g.outer_ratio
    };
    ensure!(h.is_finite() && h > 0.0, "FEM 高度与节距的比例不可表示");
    let run = |n: usize| -> Result<(f64, f64)> {
        let nz = if straight { 1 } else { n + n / 2 };
        let mesh = mesh::Mesh::build(g, p, n, nz, h)?;
        let matrix = element::assemble(&mesh)?;
        let xy = matrix
            .conductivity(&mesh, Axis::X)
            .context("FEM 面内计算失败")?;
        let z = matrix
            .conductivity(&mesh, Axis::Z)
            .context("FEM 厚向计算失败")?;
        Ok((xy, z))
    };
    let fine = run(n)?;
    if let Some(tol) = options.relative_tolerance {
        let coarse = run(n / 2)?;
        let ex = (coarse.0 / fine.0 - 1.0).abs();
        let ez = (coarse.1 / fine.1 - 1.0).abs();
        ensure!(
            ex.max(ez) <= tol,
            "FEM 网格收敛检查失败，mesh={} 与 {n} 的相对变化 kx={ex:.4e}, kz={ez:.4e}，超过 fem.relative_tolerance={tol}，请加密或检查几何与材料",
            n / 2
        );
    }
    Ok(fine)
}
