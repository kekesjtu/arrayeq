//! 从规格参数构造无量纲单胞。所有算法共用同一几何口径。

use std::f64::consts::FRAC_PI_4;

use anyhow::{Context, Result, bail, ensure};

use crate::config::{Config, DiameterKind, LayerType, Method};

#[derive(Clone, Copy)]
pub(crate) struct Geometry {
    /// 最大外径除以实际或等效节距。对于 TSV，外径包含两侧衬层。
    pub outer_ratio: f64,
    /// 铜芯直径除以外径。无衬层以及截球均取 1。
    pub core_ratio: f64,
    /// 截球高度除以焊后最大径。直壁孔取 0，表示截面不随高度变化。
    pub aspect: f64,
    pub full_square: bool,
}

fn positive(field: &str, value: f64) -> Result<()> {
    ensure!(value.is_finite() && value > 0.0, "{field} 必须是有限正数");
    Ok(())
}

impl Geometry {
    pub fn new(input: &Config) -> Result<Self> {
        let diameter = input.diameter_um;
        positive("diameter_um", diameter)?;
        if let Some(h) = input.height_um {
            positive("height_um", h)?;
        }
        let (outer, core_ratio, aspect) = match input.kind {
            LayerType::Tsv => {
                ensure!(
                    input.diameter_kind.is_none(),
                    "TSV 的 diameter_um 固定为芯径，不接受 diameter_kind"
                );
                let t = input.liner_thickness_um.unwrap_or(0.0);
                ensure!(
                    t.is_finite() && t >= 0.0,
                    "liner_thickness_um 必须是有限非负数"
                );
                let outer = diameter + 2.0 * t;
                ensure!(
                    outer.is_finite() && (t == 0.0 || outer > diameter),
                    "diameter_um 和 liner_thickness_um 无法形成可分辨的外径"
                );
                (outer, diameter / outer, 0.0)
            }
            LayerType::C4 | LayerType::Bga => {
                ensure!(
                    input.liner_thickness_um.is_none() && input.liner.is_none(),
                    "liner 和 liner_thickness_um 只适用于 TSV"
                );
                let h = input
                    .height_um
                    .context("C4 / BGA 必须提供焊后层高 height_um")?;
                let outer = match input.diameter_kind.unwrap_or(DiameterKind::Max) {
                    DiameterKind::Max => diameter,
                    DiameterKind::Contact => diameter.hypot(h),
                    DiameterKind::Preform => {
                        ensure!(diameter > h, "回流前球径 diameter_um 必须大于 height_um");
                        // 保持原球体积，计算焊后截球的最大横径。
                        let x = h / diameter;
                        diameter * ((2.0 / x + x * x) / 3.0).sqrt()
                    }
                };
                ensure!(
                    outer.is_finite() && outer > h,
                    "截球的焊后最大横径必须大于 height_um，请核对 diameter_um 和 diameter_kind"
                );
                let t = h / outer;
                ensure!(
                    t > 0.0 && t < 1.0,
                    "无法分辨截球高度或接触圆，请检查尺寸精度"
                );
                (outer, 1.0, t)
            }
        };

        let (outer_ratio, full_square) = match (input.pitch_um, input.count, input.area_mm2) {
            (Some(pitch), None, None) => {
                positive("pitch_um", pitch)?;
                ensure!(
                    outer < pitch,
                    "含衬层或换算后的最大外径 {outer} µm 必须小于 pitch_um"
                );
                let q = input.occupancy.unwrap_or(1.0);
                ensure!((0.0..=1.0).contains(&q), "occupancy 必须在 [0,1] 内");
                (outer / pitch * q.sqrt(), q == 1.0)
            }
            (None, Some(count), Some(area)) => {
                ensure!(
                    input.occupancy.is_none(),
                    "count 已是实际总数，不能再指定 occupancy"
                );
                positive("area_mm2", area)?;
                ensure!(count <= 1_u64 << 53, "count 超出可精确表示的整数范围");
                // 对同一覆盖面积，个数为零时结果退化为纯基体。
                (outer / 1000.0 * (count as f64).sqrt() / area.sqrt(), false)
            }
            _ => bail!("请二选一输入 pitch_um 或成对的 count 和 area_mm2"),
        };
        ensure!(
            (0.0..1.0).contains(&outer_ratio),
            "最大外径必须小于等效节距，请检查直径、count、area_mm2 和单位"
        );
        if input.count != Some(0) && input.occupancy != Some(0.0) {
            ensure!(
                (outer_ratio * core_ratio).powi(2) > 0.0,
                "尺寸比例过小，无法分辨金属占比"
            );
        }
        Ok(Self {
            outer_ratio,
            core_ratio,
            aspect,
            full_square,
        })
    }

    /// 绝缘层和金属不能重复计量。截球用体积分数，不能直接使用最大截面。
    pub fn fractions(self) -> [f64; 3] {
        let total = self.peak_fraction() * (1.0 - self.aspect.powi(2) / 3.0);
        let metal = total * self.core_ratio.powi(2);
        [metal, total - metal, 1.0 - total]
    }

    pub fn peak_fraction(self) -> f64 {
        FRAC_PI_4 * self.outer_ratio.powi(2)
    }

    pub fn method(self, input: &Config) -> Result<Method> {
        let tsv = input.kind == LayerType::Tsv;
        match input.method {
            Method::Auto if !self.full_square => Ok(Method::Mg),
            Method::Auto if tsv => Ok(Method::Multipole),
            Method::Auto => Ok(Method::Rayleigh),
            Method::Multipole if !tsv || !self.full_square => {
                bail!("multipole 仅适用于给定 pitch_um 的满方阵 TSV")
            }
            Method::Rayleigh if tsv || !self.full_square => {
                bail!("rayleigh 仅适用于给定 pitch_um 的满方阵 C4 / BGA")
            }
            Method::Li2022 if tsv => bail!("li2022 仅适用于 C4 / BGA 截球"),
            method => Ok(method),
        }
    }
}
