//! 三类夹具共用 CLI 的输入格式，以网格 10 为数值参照。

use arrayeq::{Config, FemOptions, LayerType, Method, equivalent};
use serde::Deserialize;

#[path = "fem/sweep.rs"]
mod sweep;

#[derive(Clone, Copy, Debug, Deserialize, PartialEq)]
struct Conductivity {
    kx: f64,
    kz: f64,
}

#[derive(Deserialize)]
struct CellCase {
    case: String,
    input: Config,
    baseline: Conductivity,
    candidate: Conductivity,
    fem8: Conductivity,
    fem10: Conductivity,
}

fn cells() -> impl Iterator<Item = CellCase> {
    [
        include_str!("fixtures/tsv.json"),
        include_str!("fixtures/c4.json"),
        include_str!("fixtures/bga.json"),
    ]
    .into_iter()
    .flat_map(|data| serde_json::from_str::<Vec<CellCase>>(data).unwrap())
}

impl CellCase {
    fn solve(&self, method: Method) -> Conductivity {
        let mut cfg = self.input.clone();
        cfg.method = method;
        if method == Method::Fem {
            cfg.fem = Some(FemOptions {
                mesh: 8,
                ..Default::default()
            });
        }
        let out = equivalent(&cfg).unwrap_or_else(|err| panic!("{} {method:?}: {err}", self.case));
        assert_eq!(out.kx, out.ky, "{}", self.case);
        Conductivity {
            kx: out.kx,
            kz: out.kz,
        }
    }

    fn compare(&self, label: &str, actual: Conductivity, previous: Conductivity) {
        for (axis, k, old, fine) in [
            ("kx", actual.kx, previous.kx, self.fem10.kx),
            ("kz", actual.kz, previous.kz, self.fem10.kz),
        ] {
            // 允许偏差比基线多 0.01 个百分点，也允许算法精度提高。
            let error = (k / fine - 1.0).abs();
            let limit = (old / fine - 1.0).abs() + 0.0001;
            assert!(
                error <= limit,
                "{} {label} {axis}: 计算值 {k}，细网格 {fine}，相对偏差 {error} 超过 {limit}",
                self.case
            );
        }
    }
}

// 常规测试也运行少量显式求解，覆盖无衬层、薄壳、密排和两种截球基体。
#[test]
fn representative_cells_match_fine_mesh_and_preserve_storage() {
    let cases: Vec<_> = cells().collect();
    for name in [
        "cu-si-cell-01",
        "cu-si-cell-02",
        "cu-si-ref-095",
        "sn-uf-cell-01",
        "sn-air-cell-01",
    ] {
        let sample = cases.iter().find(|s| s.case == name).unwrap();
        let mut cfg = sample.input.clone();
        let fast = equivalent(&cfg).unwrap();
        cfg.method = Method::Fem;
        cfg.fem = Some(FemOptions {
            mesh: 4,
            ..Default::default()
        });
        let p = equivalent(&cfg).unwrap();
        assert!((p.kx / sample.fem10.kx - 1.0).abs() < 0.001, "{name} kx");
        assert!((p.kz / sample.fem10.kz - 1.0).abs() < 0.002, "{name} kz");
        if cfg.kind == LayerType::Tsv {
            assert!((p.kz / fast.kz - 1.0).abs() < 0.00001, "{name} 厚向并联");
        } else {
            for (method, limit) in [
                (Method::Closed, 0.002),
                (Method::Green, 0.001),
                (Method::Compact, 0.001),
            ] {
                let result = sample.solve(method);
                assert!(
                    (result.kx / sample.fem10.kx - 1.0).abs() < limit,
                    "{name} {method:?} kx"
                );
                assert!(
                    (result.kz / sample.fem10.kz - 1.0).abs() < limit,
                    "{name} {method:?} kz"
                );
            }
        }
        assert_eq!(fast.density, p.density);
        assert_eq!(fast.specific_heat, p.specific_heat);
    }
}

#[test]
fn equivalent_layers_against_explicit_cells() {
    for c in cells() {
        let auto = c.solve(Method::Auto);
        let expected = match c.input.kind {
            LayerType::Tsv => Method::Multipole,
            LayerType::C4 | LayerType::Bga => Method::Green,
        };
        assert_eq!(auto, c.solve(expected), "{} 默认分派", c.case);
        if c.input.kind == LayerType::Tsv {
            c.compare("multipole", auto, c.baseline);
            c.compare("mg", c.solve(Method::Mg), c.candidate);
        }
    }
}

#[test]
#[ignore = "用网格 8 复算全部单胞，与网格 10 对照，建议使用 release 模式"]
fn recompute_all_cells_at_mesh8() {
    // 独立单胞可并发复算。限制并发量，避免多份稀疏分解同时占用过多内存。
    let cases: Vec<_> = cells().collect();
    let workers = std::thread::available_parallelism().map_or(1, |n| n.get().min(4));
    let mut completed = 0;
    for batch in cases.chunks(40) {
        std::thread::scope(|scope| {
            for chunk in batch.chunks(batch.len().div_ceil(workers)) {
                scope.spawn(move || {
                    for c in chunk {
                        c.compare("fem8", c.solve(Method::Fem), c.fem8);
                    }
                });
            }
        });
        completed += batch.len();
        println!("网格 8 已复算 {completed} / {} 组单胞", cases.len());
    }
}
