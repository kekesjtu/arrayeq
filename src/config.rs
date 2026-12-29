//! 输入 JSON 的形状和反序列化。几何与材料的物理约束由求解入口统一检查。

use std::collections::BTreeMap;
use std::fmt;
use std::marker::PhantomData;

use anyhow::{Context, Result};
use serde::de::{Error, MapAccess, Visitor, value::MapAccessDeserializer};
use serde::{Deserialize, Deserializer};

use crate::fem::FemOptions;
use crate::material::Material;

// 模型选择器必须是字符串，不能接受 {"tsv": null} 一类的外部标记。
#[derive(Debug, Clone, Copy, Deserialize, PartialEq, Eq)]
#[serde(variant_identifier, rename_all = "lowercase")]
pub enum LayerType {
    Tsv,
    #[serde(alias = "bump")]
    C4,
    Bga,
}

#[derive(Debug, Clone, Copy, Default, Deserialize, PartialEq, Eq)]
#[serde(variant_identifier, rename_all = "snake_case")]
pub enum Method {
    /// 满方阵 TSV 用 Multipole，满方阵 C4/BGA 用 Green，其余布局用 Mg。
    #[default]
    Auto,
    /// 显式求解三维单胞，两方向共用同一几何和材料。
    Fem,
    /// 满方阵 C4/BGA 的闭式近似，可用于复现原默认结果。
    Closed,
    /// 满方阵 C4/BGA 的默认 Green 函数近似，面内 X16、厚向 G4。
    Green,
    /// 满方阵 C4/BGA 的小矩阵对照法，最大分解阶数为 5。
    Compact,
    Multipole,
    Rayleigh,
    Mg,
    Volume,
    SeriesParallel,
    ParallelSeries,
    Li2022,
}

/// 单层输入。择一指定节距或实际总数与面积，所有材料名都在本层内解析。
#[derive(Debug, Clone, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Config {
    #[serde(rename = "type")]
    pub kind: LayerType,
    /// TSV 的芯径，或 C4、BGA 的焊后最大横径，单位 µm。
    pub diameter_um: f64,
    pub pitch_um: Option<f64>,
    pub count: Option<u64>,
    pub area_mm2: Option<f64>,
    pub occupancy: Option<f64>,
    pub height_um: Option<f64>,
    pub liner_thickness_um: Option<f64>,
    pub metal: Option<String>,
    pub base: Option<String>,
    pub liner: Option<String>,
    #[serde(default, deserialize_with = "materials")]
    pub materials: BTreeMap<String, Material>,
    #[serde(default)]
    pub method: Method,
    /// 仅在明确选用 method=fem 时设置。
    #[serde(default, deserialize_with = "fem_options")]
    pub fem: Option<FemOptions>,
}

fn fem_options<'de, D: Deserializer<'de>>(de: D) -> Result<Option<FemOptions>, D::Error> {
    Object::<FemOptions>::deserialize(de).map(|obj| Some(obj.0))
}

// Serde 默认允许用字段位置数组替代结构体。JSON 接口只接收具名对象。
struct Object<T>(T);

impl<'de, T: Deserialize<'de>> Deserialize<'de> for Object<T> {
    fn deserialize<D: Deserializer<'de>>(de: D) -> Result<Self, D::Error> {
        struct Map<T>(PhantomData<T>);
        impl<'de, T: Deserialize<'de>> Visitor<'de> for Map<T> {
            type Value = Object<T>;

            fn expecting(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
                f.write_str("JSON 对象")
            }

            fn visit_map<A: MapAccess<'de>>(self, map: A) -> Result<Self::Value, A::Error> {
                T::deserialize(MapAccessDeserializer::new(map)).map(Object)
            }
        }
        de.deserialize_map(Map(PhantomData))
    }
}

fn materials<'de, D: Deserializer<'de>>(de: D) -> Result<BTreeMap<String, Material>, D::Error> {
    struct Materials;
    impl<'de> Visitor<'de> for Materials {
        type Value = BTreeMap<String, Material>;

        fn expecting(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
            f.write_str("材料名称到物性的 JSON 对象")
        }

        fn visit_map<A: MapAccess<'de>>(self, mut map: A) -> Result<Self::Value, A::Error> {
            let mut result = BTreeMap::new();
            while let Some(name) = map.next_key::<String>()? {
                if result.contains_key(&name) {
                    return Err(A::Error::custom(format!(
                        "materials 中的材料名重复 '{name}'"
                    )));
                }
                result.insert(name, map.next_value::<Object<Material>>()?.0);
            }
            Ok(result)
        }
    }
    de.deserialize_map(Materials)
}

/// 读取一个 UTF-8 JSON 对象。支持 UTF-8 BOM，拒绝尾随的第二个对象。
pub fn parse(input: &[u8]) -> Result<Config> {
    let bytes = input.strip_prefix(&[0xef, 0xbb, 0xbf]).unwrap_or(input);
    let mut de = serde_json::Deserializer::from_slice(bytes);
    let config: Object<Config> =
        serde_path_to_error::deserialize(&mut de).context("JSON 配置无效")?;
    de.end().context("JSON 对象后存在多余内容")?;
    Ok(config.0)
}
