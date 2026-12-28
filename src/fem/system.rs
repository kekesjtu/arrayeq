//! 边界条件和稀疏对称正定系统。等温加载时，温度关于加载中面反对称。
use super::mesh::Mesh;
use anyhow::{Context, Result, anyhow, ensure};
use faer::linalg::solvers::Solve;
use faer::sparse::{SparseColMat, Triplet};
use faer::{Col, Side};

pub(super) enum Axis {
    X,
    Z,
}

pub(super) struct Matrix {
    pub edges: SparseColMat<u32, f64>,
}

#[derive(Clone, Copy, PartialEq)]
enum Node {
    Cold,
    Hot,
    Free(usize),
}

impl Node {
    fn value(self, t: &Col<f64>) -> f64 {
        match self {
            Self::Cold => 0.0,
            Self::Hot => 1.0,
            Self::Free(i) => t[i],
        }
    }
}

struct Domain {
    nodes: Vec<Node>,
    count: usize,
}

impl Domain {
    fn new(mesh: &Mesh, axis: usize, extent: f64) -> Self {
        let mut count = 0;
        let mut nodes = Vec::with_capacity(mesh.points.len());
        for (i, point) in mesh.points.iter().enumerate() {
            // 正方阵列厚向加载，关于 x=y 镜面对称。两侧共享温度自由度，
            // 面积、刚度和端面热流仍在完整的八分之一单胞上积分。
            if axis == 2 {
                let mirror = mesh.transpose_xy(i);
                if mirror < i {
                    nodes.push(nodes[mirror]);
                    continue;
                }
            }
            let x = point[axis];
            nodes.push(if x == 0.0 {
                Node::Cold
            } else if x == extent {
                Node::Hot
            } else {
                count += 1;
                Node::Free(count - 1)
            });
        }
        Self { nodes, count }
    }
}

impl Matrix {
    fn solve(&self, domain: &Domain) -> Result<Col<f64>> {
        let count = domain.count;
        let mut diag = vec![0.; count];
        let mut rhs = Col::<f64>::zeros(count);
        let mut entries = Vec::new();
        entries
            .try_reserve_exact(self.edges.val().len() + count)
            .context("FEM 边界消元内存不足")?;
        let nodes = &domain.nodes;
        for edge in self.edges.triplet_iter() {
            let g = *edge.val;
            let (a, b) = (nodes[edge.row], nodes[edge.col]);
            if a == b {
                continue;
            }
            for (i, j) in [(a, b), (b, a)] {
                if let Node::Free(i) = i {
                    diag[i] += g;
                    if let Node::Hot = j {
                        rhs[i] += g;
                    }
                }
            }
            if let (Node::Free(i), Node::Free(j)) = (a, b) {
                entries.push(Triplet::new(i.max(j) as u32, i.min(j) as u32, -g));
            }
        }
        // 对称对角均衡，缓解薄衬层以及焊料/空气高反差造成的病态。
        for (i, d) in diag.iter_mut().enumerate() {
            ensure!(d.is_finite() && *d > 0., "FEM 刚度矩阵的对角元异常");
            *d = d.sqrt().recip();
            rhs[i] *= *d;
        }
        for v in &mut entries {
            v.val *= diag[v.row as usize] * diag[v.col as usize];
        }
        entries.extend((0..count as u32).map(|i| Triplet::new(i, i, 1.0)));
        let stiffness = SparseColMat::<u32, f64>::try_new_from_triplets(count, count, &entries)
            .context("FEM 组装消元后的矩阵失败")?;
        drop(entries);
        let factor = stiffness.sp_cholesky(Side::Lower).map_err(|e| {
            anyhow!("FEM Cholesky 分解失败，请检查几何及材料或降低网格规模 ({e:?})")
        })?;
        factor.solve_in_place(&mut rhs);
        for (i, scale) in diag.into_iter().enumerate() {
            rhs[i] *= scale;
        }
        ensure!(rhs.iter().all(|x| x.is_finite()), "FEM 温度解含非有限数值");
        Ok(rhs)
    }

    pub fn conductivity(&self, mesh: &Mesh, axis: Axis) -> Result<f64> {
        let (index, extent, area) = match axis {
            Axis::X => (0, 1.0, mesh.h),
            Axis::Z => (2, mesh.h, 1.0),
        };
        let domain = Domain::new(mesh, index, extent);
        let t = self.solve(&domain)?;
        // 由单元反力和能量独立复核冷热端功率，避免直接取角点的单元梯度。
        let (mut hot, mut cold, mut energy) = (0., 0., 0.);
        let nodes = &domain.nodes;
        for e in self.edges.triplet_iter() {
            let (a, b) = (nodes[e.row], nodes[e.col]);
            let d = a.value(&t) - b.value(&t);
            let power = e.val * d;
            energy += power * d;
            for (node, q) in [(a, power), (b, -power)] {
                match node {
                    Node::Cold => cold -= q,
                    Node::Hot => hot += q,
                    Node::Free(_) => (),
                }
            }
        }
        ensure!(
            hot > 0. && (cold / hot - 1.0).abs() < 1e-6 && (energy / hot - 1.).abs() < 1e-6,
            "FEM 输入与输出热流或能量不平衡，请检查材料反差和几何比例"
        );
        // 缩减域的温差为 1，长度和端面面积均取自同一个八分之一单胞。
        let k = hot * extent / area;
        ensure!(k.is_finite() && k > 0.0, "FEM 等效热导率超出有限正数范围");
        Ok(k)
    }
}
