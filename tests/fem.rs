//! 在同一几何和端面条件下，用独立 FEM 解对照快速算法和内置单胞求解器。
//! 夹具只带几何、材料导热率与 FEM 数值。边界条件见 docs/reference/README.md。

use arrayeq::{Properties, calculate};
use serde::Deserialize;
use serde_json::{Value, json};

#[derive(Default)]
struct Errors {
    sum: f64,
    max: f64,
    n: usize,
}

impl Errors {
    fn add(&mut self, predicted: f64, fem: f64) {
        let pct = (predicted / fem - 1.0).abs() * 100.0;
        self.max = self.max.max(pct);
        self.sum += pct;
        self.n += 1;
    }

    fn check(&self, label: &str, mean_limit: f64, max_limit: f64) {
        let mean = self.sum / self.n as f64;
        println!(
            "{label}，{} 组，平均 {mean:.8}% ，最大 {:.8}%",
            self.n, self.max
        );
        assert!(
            mean < mean_limit && self.max < max_limit,
            "{label} 超出目标偏差"
        );
    }
}

fn solve(input: Value) -> Properties {
    let out = calculate(&serde_json::to_vec(&input).unwrap()).unwrap();
    assert_eq!(out.kx, out.ky);
    out
}

fn tsv_cases() -> impl Iterator<Item = (Value, f64, f64)> {
    #[derive(Deserialize)]
    struct Sample {
        d: f64,
        t: f64,
        p: f64,
        kx: f64,
        kz: f64,
    }
    let cases: Vec<Sample> = serde_json::from_str(include_str!("fixtures/tsv_fem.json")).unwrap();
    cases.into_iter().map(|c| {
        let input = json!({"type":"tsv","diameter_um":c.d,"liner_thickness_um":c.t,"pitch_um":c.p});
        (input, c.kx, c.kz)
    })
}

#[test]
fn coated_tsv_against_conforming_fem() {
    let (mut xy, mut z, mut mg) = (Errors::default(), Errors::default(), Errors::default());
    for (mut input, kx, kz) in tsv_cases() {
        let result = solve(input.clone());
        xy.add(result.kx, kx);
        z.add(result.kz, kz);
        input["method"] = json!("mg");
        mg.add(solve(input).kx, kx);
    }
    xy.check("TSV 四项多极展开", 0.004, 0.17);
    z.check("TSV 面积并联", 0.000001, 0.000001);
    mg.check("TSV 包覆圆柱 MG", 0.92, 22.1);
}

fn solder_cases() -> impl Iterator<Item = (Value, f64, f64)> {
    #[derive(Deserialize)]
    struct Sample {
        d: f64,
        p: f64,
        h: f64,
        ks: f64,
        kb: f64,
        kx: f64,
        kz: f64,
    }
    let cases: Vec<Sample> =
        serde_json::from_str(include_str!("fixtures/solder_fem.json")).unwrap();
    cases.into_iter().map(|c| {
        let input = json!({
            "type":if c.kb<0.1 {"bga"} else {"c4"},
            "diameter_um":c.d,"height_um":c.h,"pitch_um":c.p,
            "metal":if c.ks==50.9 {"sn63"} else {"sac305"},
            "base":if c.kb<0.1 {"air"} else if c.kb==0.2 {"li_uf"} else {"epoxy"}
        });
        (input, c.kx, c.kz)
    })
}

#[test]
fn solder_against_3d_fem() {
    let (mut xy, mut z, mut mg) = (Errors::default(), Errors::default(), Errors::default());
    for (mut input, kx, kz) in solder_cases() {
        let result = solve(input.clone());
        xy.add(result.kx, kx);
        z.add(result.kz, kz);
        input["method"] = json!("mg");
        mg.add(solve(input).kx, kx);
    }
    xy.check("焊点分片 Rayleigh", 2.18, 5.68);
    z.check("焊点两界调和估计", 0.47, 2.26);
    mg.check("焊点分片 MG", 3.87, 11.1);
}

fn run_cells(cases: impl Iterator<Item = (Value, f64, f64)>) -> (Errors, Errors) {
    let (mut xy, mut z) = (Errors::default(), Errors::default());
    for (mut input, kx, kz) in cases {
        input["method"] = json!("fem");
        let result = solve(input);
        xy.add(result.kx, kx);
        z.add(result.kz, kz);
    }
    (xy, z)
}

#[test]
#[ignore = "104 组三维单胞，建议使用 release 模式"]
fn cell_tsv_sweep() {
    let (xy, z) = run_cells(tsv_cases());
    xy.check("TSV 单胞 FEM 面内", 0.001, 0.02);
    z.check("TSV 单胞 FEM 厚向", 0.0001, 0.0002);
}

#[test]
#[ignore = "90 组三维单胞，建议使用 release 模式"]
fn cell_solder_sweep() {
    let (xy, z) = run_cells(solder_cases());
    xy.check("焊点单胞 FEM 面内", 0.04, 0.08);
    z.check("焊点单胞 FEM 厚向", 0.20, 0.75);
}
