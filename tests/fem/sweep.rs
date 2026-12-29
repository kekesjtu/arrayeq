//! 满方阵焊点的数值回归。三种方法共用夹具中的几何、显式材料和两档 FEM。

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

    fn report(&mut self, group: &str, method: &str, axis: &str) -> (f64, f64) {
        self.values.sort_unstable_by(f64::total_cmp);
        let n = self.values.len();
        let mean = self.values.iter().sum::<f64>() / n as f64;
        let p95 = self.values[(95 * n).div_ceil(100) - 1];
        let (max, case) = &self.worst;
        println!("{group} {n:3} {method:7} {axis} {mean:10.6} {p95:10.6} {max:10.6}  {case}");
        (mean, p95)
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
        let green = sample.solve(Method::Green);
        let compact = sample.solve(Method::Compact);
        // 夹具中的 baseline 固定对应 closed，与当前默认分派无关。
        sample.compare("closed", closed, sample.baseline);
        sample.compare("compact", compact, sample.candidate);
        record(&mut groups, &sample, "closed", closed, [2.0, 1.5]);
        // 含小接触圆。一些算例的 FEM10 网格偏差已超过 0.1%。
        record(&mut groups, &sample, "green", green, [0.04, 0.30]);
        record(&mut groups, &sample, "compact", compact, [0.25, 0.4]);
    }
    println!("批次 组数 方法 方向 平均(%) P95(%) 最大(%) 最大偏差单胞");
    for ((group, method, axis), mut errors) in groups {
        let (mean, p95) = errors.report(group, method, axis);
        if group == "全部 vs FEM10" && method == "green" {
            let (avg_limit, p95_limit) = if axis == "kx" {
                (0.001, 0.003)
            } else {
                (0.01, 0.04)
            };
            assert!(mean < avg_limit, "green {axis} 平均偏差 {mean}%");
            assert!(p95 < p95_limit, "green {axis} P95 偏差 {p95}%");
        }
    }
}

/// 用试温和守恒试流包围的连续解复核厚向精度，避免把粗网格偏差当作算法误差。
#[test]
fn green_axial_error_against_energy_bounds() {
    let bounds: BTreeMap<String, [f64; 2]> =
        serde_json::from_str(include_str!("../fixtures/green-axial.json")).unwrap();
    let samples: BTreeMap<_, _> = cells().map(|s| (s.case.clone(), s)).collect();
    let mut worst = Errors::default();
    for (name, [lo, hi]) in bounds {
        let sample = &samples[&name];
        let z = sample.solve(Method::Green).kz;
        let upper = 100.0 * (z / lo - 1.0).abs().max((z / hi - 1.0).abs());
        assert!(upper < 0.04, "{} 厚向误差上界 {upper}%", sample.case);
        worst.record(&sample.case, upper);
    }
    let (mean, p95) = worst.report("连续误差上界(%)", "green", "kz");
    assert!(mean < 0.003 && p95 < 0.015, "平均 {mean}% P95 {p95}%");
}
