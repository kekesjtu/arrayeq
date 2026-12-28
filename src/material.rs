//! 材料采用与 rdleq 相同的三个带单位字段。预设是定值示例，允许本层同名覆盖。

use anyhow::{Result, bail, ensure};
use serde::Deserialize;

use crate::config::{Config, LayerType};

#[derive(Debug, Clone, Copy, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Material {
    pub k_w_mk: f64,
    pub density_kg_m3: f64,
    pub specific_heat_j_kgk: f64,
}

impl Material {
    pub const fn new(k_w_mk: f64, density_kg_m3: f64, specific_heat_j_kgk: f64) -> Self {
        Self {
            k_w_mk,
            density_kg_m3,
            specific_heat_j_kgk,
        }
    }

    fn validate(self, name: &str) -> Result<()> {
        ensure!(
            !name.is_empty() && name.trim() == name,
            "materials 中的材料名不能为空或带首尾空格"
        );
        for (field, value) in [
            ("k_w_mk", self.k_w_mk),
            ("density_kg_m3", self.density_kg_m3),
            ("specific_heat_j_kgk", self.specific_heat_j_kgk),
        ] {
            ensure!(
                value.is_finite() && value > 0.0,
                "materials.{name}.{field} 必须是有限正数"
            );
        }
        Ok(())
    }
}

fn resolve(config: &Config, role: &str, name: &str) -> Result<Material> {
    if let Some(&material) = config.materials.get(name) {
        return Ok(material);
    }
    let (k, rho, cp) = match name {
        "cu" => (390.0, 8930.0, 385.0),
        "si" => (150.0, 2330.0, 700.0),
        "oxide" => (1.5, 2200.0, 745.0),
        "sac305" => (58.7, 7490.0, 232.0),
        "epoxy" => (0.8, 1210.0, 1172.0),
        "air" => (0.0261, 1.1614, 1007.0),
        "sn63" => (50.9, 8400.0, 150.0),
        "li_uf" => (0.2, 1120.0, 1400.0),
        "pb90" => (36.0, 10750.0, 142.0),
        _ => bail!("{role} 引用了未定义的材料 '{name}'，请检查材料名或在 materials 中定义"),
    };
    Ok(Material::new(k, rho, cp))
}

#[derive(Debug, Clone, Copy)]
pub(crate) struct Phases {
    pub metal: Material,
    pub liner: Material,
    pub base: Material,
}

impl Phases {
    pub fn resolve(config: &Config) -> Result<Self> {
        for (name, material) in &config.materials {
            material.validate(name)?;
        }
        let (metal, base) = match config.kind {
            LayerType::Tsv => ("cu", "si"),
            LayerType::C4 => ("sac305", "epoxy"),
            LayerType::Bga => ("sac305", "air"),
        };
        let metal = resolve(config, "metal", config.metal.as_deref().unwrap_or(metal))?;
        let base = resolve(config, "base", config.base.as_deref().unwrap_or(base))?;
        let liner = if config.liner_thickness_um.unwrap_or(0.0) > 0.0 {
            resolve(config, "liner", config.liner.as_deref().unwrap_or("oxide"))?
        } else {
            ensure!(
                config.liner.is_none(),
                "指定 liner 材料时须给出正的 liner_thickness_um"
            );
            // 无壳时体积分数为零，所有截面都退化为两相。
            metal
        };
        Ok(Self { metal, liner, base })
    }
}
