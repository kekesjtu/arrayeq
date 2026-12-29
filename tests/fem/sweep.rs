//! 满方阵焊点的数值回归。两种方法共用夹具中的几何、显式材料和两档 FEM。

use super::{CellCase, Conductivity, cells};
use arrayeq::{LayerType, Method};
use std::collections::BTreeMap;

fn batch(case: &str) -> &'static str {
    match case.split('-').nth(2) {
        Some("ref") => "参数扫描",
        Some("cell") => "代表单胞",
        Some("hold") => "扩展几何",
        Some("probe") => "扩展反差",
        Some("bench") => "基准计时",
        Some("check") => "独立留出",
        _ => "材料与几何扫描",
    }
}

#[derive(Default)]
struct Errors {
    values: Vec<f64>,
    worst: (f64, String),
}

impl Errors {
    fn record(&mut self, case: &str, error: f64) {
        if error > self.worst.0 {
            self.worst = (error, case.to_owned());
        }
        self.values.push(error);
    }

    fn report(&mut self, group: &str, method: &str, axis: &str) {
        self.values.sort_unstable_by(f64::total_cmp);
        let n = self.values.len();
        let mean = self.values.iter().sum::<f64>() / n as f64;
        let p95 = self.values[(95 * n).div_ceil(100) - 1];
        let (max, case) = &self.worst;
        println!("{group} {n:3} {method:7} {axis} {mean:9.5} {p95:9.5} {max:9.5}  {case}");
    }
}

fn record(
    groups: &mut BTreeMap<(&'static str, &'static str, &'static str), Errors>,
    sample: &CellCase,
    method: &'static str,
    result: Conductivity,
    limits: [f64; 2],
) {
    let kind = if sample.input.kind == LayerType::C4 {
        "C4"
    } else {
        "BGA"
    };
    let check = sample.case.split('-').nth(2) == Some("check");
    for (axis, k, fine, coarse, limit) in [
        ("kx", result.kx, sample.fem10.kx, sample.fem8.kx, limits[0]),
        ("kz", result.kz, sample.fem10.kz, sample.fem8.kz, limits[1]),
    ] {
        let error = 100.0 * (k / fine - 1.0).abs();
        assert!(
            error < limit,
            "{} {method} {axis} 偏差 {error}% 超过 {limit}%",
            sample.case
        );
        let mut add = |group, value| {
            groups
                .entry((group, method, axis))
                .or_default()
                .record(&sample.case, value);
        };
        add("全部 vs FEM10", error);
        add("全部 vs FEM8", 100.0 * (k / coarse - 1.0).abs());
        add(kind, error);
        add(batch(&sample.case), error);
        if !check {
            add("不含留出组", error);
        }
    }
}

#[test]
fn compare_solder_methods() {
    let mut groups = BTreeMap::new();
    for sample in cells().filter(|s| s.input.kind != LayerType::Tsv) {
        let closed = sample.solve(Method::Closed);
        let compact = sample.solve(Method::Compact);
        sample.compare("compact", compact, sample.candidate);
        record(&mut groups, &sample, "closed", closed, [2.0, 1.5]);
        record(&mut groups, &sample, "compact", compact, [0.25, 0.4]);
    }
    println!("批次 组数 方法 方向 平均(%) P95(%) 最大(%) 最大偏差单胞");
    for ((group, method, axis), mut errors) in groups {
        errors.report(group, method, axis);
    }
}
