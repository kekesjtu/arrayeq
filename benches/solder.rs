//! cargo bench --locked --bench solder [-- --all-cases --no-fem]。
//! 只计 equivalent 的单次耗时。快速模型成批计时，显式方法每个输入重新建网求解。

use arrayeq::{Config, FemOptions, Method, Properties, equivalent};
use serde::Deserialize;
use std::hint::black_box;
use std::time::Instant;

#[derive(Deserialize)]
struct Cell {
    case: String,
    input: Config,
    fem10: Reference,
}

#[derive(Deserialize)]
struct Reference {
    kx: f64,
    kz: f64,
}

struct Run {
    method: Method,
    mesh: Option<usize>,
    calls: usize,
    micros: Vec<f64>,
    errors: [Vec<f64>; 2],
}

impl Run {
    fn new(method: Method, mesh: Option<usize>) -> Self {
        Self {
            method,
            mesh,
            calls: 1,
            micros: Vec::new(),
            errors: Default::default(),
        }
    }

    fn measure(&self, cell: &Cell) -> (f64, Properties) {
        let mut cfg = cell.input.clone();
        cfg.method = self.method;
        cfg.fem = self.mesh.map(|mesh| FemOptions {
            mesh,
            relative_tolerance: None,
        });
        let solve = || {
            black_box(equivalent(black_box(&cfg)).unwrap_or_else(|err| {
                panic!("{} {:?} {:?} {err}", cell.case, self.method, self.mesh)
            }))
        };
        let start = Instant::now();
        let mut p = solve();
        for _ in 1..self.calls {
            p = solve();
        }
        (start.elapsed().as_secs_f64() * 1e6 / self.calls as f64, p)
    }

    fn warm_up(&mut self, cell: &Cell) {
        // 每种方法先预热，批量倍增到至少 2 ms，再固定重复次数。
        self.measure(cell);
        if self.method != Method::Fem {
            while self.measure(cell).0 * (self.calls as f64) < 2000.0 {
                self.calls *= 2;
            }
        }
    }

    fn sample(&mut self, cell: &Cell) {
        let (us, p) = self.measure(cell);
        self.micros.push(us);
        self.errors[0].push(100.0 * (p.kx / cell.fem10.kx - 1.0).abs());
        self.errors[1].push(100.0 * (p.kz / cell.fem10.kz - 1.0).abs());
    }

    fn print(&mut self) {
        let n = self.micros.len();
        let mean = |v: &[f64]| v.iter().sum::<f64>() / n as f64;
        self.micros.sort_unstable_by(f64::total_cmp);
        let median = (self.micros[(n - 1) / 2] + self.micros[n / 2]) / 2.0;
        let p95 = self.micros[(95 * n).div_ceil(100) - 1];
        let name = self
            .mesh
            .map_or_else(|| format!("{:?}", self.method), |m| format!("FEM{m}"));
        println!(
            "{name:16} {:6} {:13.3} {median:13.3} {p95:13.3} {:11.5} {:11.5}",
            self.calls,
            mean(&self.micros),
            mean(&self.errors[0]),
            mean(&self.errors[1])
        );
    }
}

fn main() {
    let all = std::env::args().any(|arg| arg == "--all-cases");
    let cells: Vec<_> = [
        include_str!("../tests/fixtures/c4.json"),
        include_str!("../tests/fixtures/bga.json"),
    ]
    .into_iter()
    .flat_map(|json| serde_json::from_str::<Vec<Cell>>(json).unwrap())
    .filter(|cell| all || cell.case.contains("-bench-"))
    .collect();
    let mut runs = vec![
        Run::new(Method::Closed, None),
        Run::new(Method::Compact, None),
    ];
    if !std::env::args().any(|arg| arg == "--no-fem") {
        runs.extend([6, 8, 10].map(|mesh| Run::new(Method::Fem, Some(mesh))));
    }
    println!("{} 组单胞，逐例串行计算，误差参照 FEM10", cells.len());
    let started = Instant::now();
    for run in &mut runs {
        run.warm_up(&cells[0]);
    }
    for (i, cell) in cells.iter().enumerate() {
        for run in &mut runs {
            run.sample(cell);
        }
        runs.rotate_left(1);
        if (i + 1) % 20 == 0 || i + 1 == cells.len() {
            println!(
                "已完成 {} / {}，累计 {:.1} 秒",
                i + 1,
                cells.len(),
                started.elapsed().as_secs_f64()
            );
        }
    }
    let shift = cells.len() % runs.len();
    runs.rotate_right(shift);
    println!(
        "模型              重复      均值(µs)    中位数(µs)       P95(µs)  kx平均(%)  kz平均(%)"
    );
    for run in &mut runs {
        run.print();
    }
}
