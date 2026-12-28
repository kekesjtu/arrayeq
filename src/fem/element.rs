//! 27 节点等参六面体，3×3×3 Gauss 体积分和 3×3 表面积分。
//! 节点顺序为 i + 3j + 9k。每个单元内部材料常数已由网格指定。

use super::mesh::{Mesh, Point};
use super::system::Matrix;
use anyhow::{Context, Result, ensure};
use faer::sparse::{SparseColMat, Triplet};

const GAUSS: [(f64, f64); 3] = [
    (-0.7745966692414834, 5. / 9.),
    (0., 8. / 9.),
    (0.7745966692414834, 5. / 9.),
];

/// 一维节点位于 -1、0、1。
fn lagrange(x: f64) -> ([f64; 3], [f64; 3]) {
    (
        [0.5 * x * (x - 1.), 1. - x * x, 0.5 * x * (x + 1.)],
        [x - 0.5, -2. * x, x + 0.5],
    )
}

struct GaussPoint {
    grad: [Point; 27],
    weight: f64,
}

fn quadrature() -> Vec<GaussPoint> {
    let mut result = Vec::with_capacity(27);
    for (w, ww) in GAUSS {
        let (c, dc) = lagrange(w);
        for (v, wv) in GAUSS {
            let (b, db) = lagrange(v);
            for (u, wu) in GAUSS {
                let (a, da) = lagrange(u);
                let grad = std::array::from_fn(|id| {
                    let (i, j, k) = (id % 3, id / 3 % 3, id / 9);
                    [
                        da[i] * b[j] * c[k],
                        a[i] * db[j] * c[k],
                        a[i] * b[j] * dc[k],
                    ]
                });
                result.push(GaussPoint {
                    grad,
                    weight: wu * wv * ww,
                });
            }
        }
    }
    result
}

fn cross(a: Point, b: Point) -> Point {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

fn dot(a: Point, b: Point) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

fn difference(a: Point, b: Point) -> Point {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}

fn jacobian(points: &[Point; 27], grad: &[Point; 27]) -> [Point; 3] {
    // 先移到单元局部原点，降低计算薄壳雅可比时的相消误差。
    let mut j = [[0.0; 3]; 3];
    for (&x, d) in points.iter().zip(grad) {
        let r = difference(x, points[13]);
        for (column, derivative) in j.iter_mut().zip(d) {
            for m in 0..3 {
                column[m] += derivative * r[m];
            }
        }
    }
    j
}

fn stiffness(points: &[Point; 27], rule: &[GaussPoint], k: f64) -> Result<[[f64; 27]; 27]> {
    let mut local = [[0.0; 27]; 27];
    for q in rule {
        let [a, b, c] = jacobian(points, &q.grad);
        let (u, v, w) = (cross(b, c), cross(c, a), cross(a, b));
        let det = dot(a, u);
        ensure!(
            det.is_finite() && det > 0.0,
            "FEM 单元雅可比非正或非有限，请检查接触圆、间隙与衬层厚度"
        );
        // 物理坐标梯度乘以 det(J)。两个梯度各带一个分母，体积元抵消一个。
        let gradient = q
            .grad
            .map(|d| std::array::from_fn(|m| d[0] * u[m] + d[1] * v[m] + d[2] * w[m]));
        let scale = q.weight * k / det;
        for (i, row) in local.iter_mut().enumerate() {
            for j in 0..i {
                row[j] += scale * dot(gradient[i], gradient[j]);
            }
        }
    }
    Ok(local)
}

/// 按曲边单元的面映射校验网格覆盖的几何面积。
fn face_area(face: [usize; 9], points: &[Point]) -> f64 {
    let mut area = 0.0;
    for (v, wv) in GAUSS {
        let (b, db) = lagrange(v);
        for (u, wu) in GAUSS {
            let (a, da) = lagrange(u);
            let (mut xu, mut xv) = ([0.; 3], [0.; 3]);
            for (id, node) in face.iter().enumerate() {
                let (i, j) = (id % 3, id / 3);
                let r = difference(points[*node], points[face[4]]);
                for m in 0..3 {
                    xu[m] += da[i] * b[j] * r[m];
                    xv[m] += a[i] * db[j] * r[m];
                }
            }
            let normal = cross(xu, xv);
            area += wu * wv * dot(normal, normal).sqrt();
        }
    }
    area
}

pub(super) fn assemble(mesh: &Mesh) -> Result<Matrix> {
    let n = mesh.points.len();
    let mut area_x = 0.0;
    let mut area_z = 0.0;
    let mut entries = Vec::new();
    entries
        .try_reserve_exact(mesh.elements.len() * 351)
        .context("FEM 单元装配内存不足")?;
    let rule = quadrature();
    for element in &mesh.elements {
        let nodes = element.nodes;
        let points = nodes.map(|i| mesh.points[i]);
        let local = stiffness(&points, &rule, element.k)?;
        // 每行和为零。只存非对角耦合，消元时再由行和恢复对角元。
        for (i, row) in local.iter().enumerate() {
            for (j, &k) in row[..i].iter().enumerate() {
                let (a, b) = (nodes[i] as u32, nodes[j] as u32);
                entries.push(Triplet::new(a.max(b), a.min(b), -k));
            }
        }
        // 外圈右半扇区的外边恒为局部 u=1，顶面为 w=1。
        let right = std::array::from_fn(|i| nodes[2 + 3 * i]);
        if right.iter().all(|&id| mesh.points[id][0] == 1.) {
            area_x += face_area(right, &mesh.points);
        }
        if points[18][2] == mesh.h {
            area_z += face_area(std::array::from_fn(|i| nodes[18 + i]), &mesh.points);
        }
    }
    for (measured, area) in [(area_x, mesh.h), (area_z, 1.)] {
        ensure!(
            (measured / area - 1.).abs() < 1e-9,
            "FEM 端面面积积分异常，请检查几何尺寸"
        );
    }
    let edges = SparseColMat::<u32, f64>::try_new_from_triplets(n, n, &entries)
        .context("FEM 刚度矩阵装配失败")?;
    ensure!(
        edges.val().iter().all(|x| x.is_finite()),
        "FEM 刚度超出浮点范围"
    );
    Ok(Matrix { edges })
}
