//! 根据阵列信息分派导热模型，保持所有方法的质量与总热容一致。

use anyhow::{Result, ensure};
use serde::Serialize;

use crate::config::{Config, LayerType, Method};
use crate::geometry::Geometry;
use crate::material::Phases;
use crate::math::{Network, chord_network};
use crate::{fem, solder, tsv};

/// 整层物性。热导率用 W/(m·K)，密度用 kg/m³，比热用 J/(kg·K)。
#[derive(Debug, Clone, Copy, PartialEq, Serialize)]
pub struct Properties {
    pub kx: f64,
    pub ky: f64,
    pub kz: f64,
    pub density: f64,
    pub specific_heat: f64,
}

fn conductivity(g: Geometry, p: Phases, method: Method, parallel: f64) -> Result<(f64, f64)> {
    if method == Method::Volume || g.outer_ratio == 0.0 {
        return Ok((parallel, parallel));
    }
    let is_tsv = g.aspect == 0.0;
    let xy = match method {
        Method::Multipole => tsv::multipole(g, p),
        Method::Rayleigh => solder::rayleigh(g, p),
        Method::Closed => return solder::closed::conductivity(g, p),
        Method::Green => return solder::green::conductivity(g, p),
        Method::Compact => return solder::compact::conductivity(g, p),
        Method::Mg if is_tsv => tsv::coated_mg(g, p),
        Method::Mg => solder::sliced_mg(g, p),
        Method::SeriesParallel | Method::ParallelSeries | Method::Li2022 => {
            let order = match method {
                Method::SeriesParallel => Network::SeriesParallel,
                Method::Li2022 => Network::Li {
                    maximum: g.outer_ratio,
                },
                _ => Network::ParallelSeries,
            };
            if is_tsv {
                chord_network(p, g.outer_ratio, g.outer_ratio * g.core_ratio, order)
            } else {
                solder::network(g, p, order)
            }
        }
        Method::Auto | Method::Volume | Method::Fem => unreachable!("解析模型已选定"),
    };
    let z = if is_tsv {
        parallel
    } else {
        let (lo, hi) = solder::axial_bounds(g, p);
        ensure!(
            lo > 0.0 && hi.is_finite() && lo <= hi * (1.0 + 1e-12),
            "厚向导热上下界异常，请检查截球尺寸与导热率"
        );
        if method == Method::Li2022 {
            hi
        } else {
            // 与 2LU/(L+U) 等价，避免乘积溢出。
            lo * (2.0 / (1.0 + lo / hi))
        }
    };
    Ok((xy, z))
}

/// 验证几何、材料和算法约束，返回一个层的五项物性。
pub fn equivalent(input: &Config) -> Result<Properties> {
    let g = Geometry::new(input)?;
    let method = g.method(input)?;
    let phases = Phases::resolve(input)?;
    ensure!(
        input.fem.is_none() || method == Method::Fem,
        "fem 选项只能与 method=fem 一同使用"
    );
    if input.kind != LayerType::Tsv && !matches!(method, Method::Volume | Method::Fem) {
        ensure!(
            phases.metal.k_w_mk >= phases.base.k_w_mk,
            "截球模型要求 metal 导热率不低于 base 导热率"
        );
    }

    let parts = [phases.metal, phases.liner, phases.base]
        .into_iter()
        .zip(g.fractions());
    let mut parallel = 0.0;
    let mut density = 0.0;
    for (mat, f) in parts.clone() {
        parallel += f * mat.k_w_mk;
        density += f * mat.density_kg_m3;
    }
    let specific_heat = parts
        .map(|(mat, f)| (f * mat.density_kg_m3 / density) * mat.specific_heat_j_kgk)
        .sum::<f64>();
    let (kx, kz) = if method == Method::Fem {
        fem::conductivity(input, g, phases)?
    } else {
        conductivity(g, phases, method, parallel)?
    };
    ensure!(
        [kx, kz, density, specific_heat]
            .into_iter()
            .all(|x| x.is_finite() && x > 0.0),
        "计算结果超出有限正数范围，请检查材料及尺寸的数量级"
    );
    Ok(Properties {
        kx,
        ky: kx,
        kz,
        density,
        specific_heat,
    })
}
