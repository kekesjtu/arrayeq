//! 按一个阵列层计算封装热物性。长度用 µm，面积用 mm²，输出采用 SI 单位。
//!
//! ```
//! let input = br#"{"type":"tsv","diameter_um":16,"pitch_um":40,"liner_thickness_um":1}"#;
//! let layer = arrayeq::calculate(input)?;
//! assert!((layer.kz - 175.2024453).abs() < 1e-6);
//! # Ok::<(), anyhow::Error>(())
//! ```
//!
//! 满方阵 C4、BGA 默认使用 Green 近似。可在同一份输入上切换算法，复用几何和材料。
//!
//! ```
//! use arrayeq::{Method, equivalent, parse};
//!
//! let mut cfg = parse(br#"{"type":"c4","diameter_um":90,"pitch_um":200,"height_um":70}"#)?;
//! let layer = equivalent(&cfg)?;
//! cfg.method = Method::Green;
//! assert_eq!(layer, equivalent(&cfg)?);
//! cfg.method = Method::Closed;
//! let previous = equivalent(&cfg)?;
//! assert_eq!(layer.density, previous.density);
//! # Ok::<(), anyhow::Error>(())
//! ```

pub mod cli;
pub mod config;
pub mod equivalence;
pub mod fem;
mod geometry;
pub mod material;
mod math;
mod solder;
mod tsv;

pub use config::{Config, LayerType, Method, parse};
pub use equivalence::{Properties, equivalent};
pub use fem::FemOptions;
pub use material::Material;

/// 解码并求解一层。库不读写文件，命令行的输出选项不属于输入 JSON。
pub fn calculate(input: &[u8]) -> anyhow::Result<Properties> {
    equivalent(&parse(input)?)
}
