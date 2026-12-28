//! 以方形中心块和两组径向环带铺满第一象限。铜芯、衬层、基体逐圈
//! 分割，共享界面节点。截球沿高度改变界面半径，靠近接触边缘加密。

use crate::geometry::Geometry;
use crate::material::Phases;
use anyhow::{Result, ensure};

pub(super) type Point = [f64; 3];

pub(super) struct Element {
    pub nodes: [usize; 27],
    pub k: f64,
}

pub(super) struct Mesh {
    pub points: Vec<Point>,
    pub elements: Vec<Element>,
    pub h: f64,
    transpose: Vec<usize>,
}

/// 每个单元的中点取两端参数的均值，防止加密后中点偏向一端。
fn graded(i: usize, n: usize, exponent: i32) -> f64 {
    let end = |j: usize| (j as f64 / n as f64).powi(exponent);
    (end(i / 2) + end(i.div_ceil(2))) * 0.5
}

struct Section {
    n: usize,
    inner: usize,
    shell: usize,
    core_power: i32,
}

impl Section {
    fn ring_count(&self) -> usize {
        self.inner + self.shell + self.n
    }
    fn size(&self) -> usize {
        (2 * self.n + 1).pow(2) + 2 * self.ring_count() * (4 * self.n + 1)
    }
    fn center(&self, x: usize, y: usize) -> usize {
        y * (2 * self.n + 1) + x
    }

    /// 同一截面内交换 x 与 y 的节点映射。厚向工况中二者的温度相同。
    fn transpose(&self) -> Vec<usize> {
        let mut map = vec![0; self.size()];
        for y in 0..=2 * self.n {
            for x in 0..=2 * self.n {
                map[self.center(x, y)] = self.center(y, x);
            }
        }
        for i in 1..=2 * self.ring_count() {
            for j in 0..=4 * self.n {
                map[self.ring(i, j)] = self.ring(i, 4 * self.n - j);
            }
        }
        map
    }

    // 角序从 x 轴沿逆时针方向转向 y 轴。在对角线和中心块边界共用节点。
    fn ring(&self, r: usize, j: usize) -> usize {
        let n = 2 * self.n;
        if r == 0 {
            if j <= n {
                self.center(n, j)
            } else {
                self.center(2 * n - j, n)
            }
        } else {
            (n + 1).pow(2) + (r - 1) * (2 * n + 1) + j
        }
    }

    fn append_points(&self, points: &mut Vec<Point>, core: f64, outer: f64, z: f64) {
        let n = 2 * self.n;
        let corner = 0.5 * core;
        for j in 0..=n {
            for i in 0..=n {
                points.push([
                    corner * (i as f64 / n as f64),
                    corner * (j as f64 / n as f64),
                    z,
                ]);
            }
        }
        for i in 1..=2 * self.ring_count() {
            for j in 0..=2 * n {
                // q 是小坐标与大坐标之比，s 是沿该射线的大坐标。
                let q = j.min(2 * n - j) as f64 / n as f64;
                let cos = 1.0 / (1.0 + q * q).sqrt();
                let s = if i <= 2 * self.inner {
                    let f = graded(2 * self.inner - i, self.inner, self.core_power);
                    f * corner + (1.0 - f) * core * cos
                } else if i <= 2 * (self.inner + self.shell) {
                    let f = (i - 2 * self.inner) as f64 / (2 * self.shell) as f64;
                    ((1.0 - f) * core + f * outer) * cos
                } else {
                    let f = graded(i - 2 * (self.inner + self.shell), self.n, 2);
                    (1.0 - f) * outer * cos + f
                };
                if j <= n {
                    points.push([s, q * s, z]);
                } else {
                    points.push([q * s, s, z]);
                }
            }
        }
    }

    fn quads(&self, p: Phases) -> Vec<([usize; 9], f64)> {
        let mut result = Vec::new();
        for j in 0..self.n {
            for i in 0..self.n {
                let nodes = std::array::from_fn(|a| self.center(2 * i + a % 3, 2 * j + a / 3));
                result.push((nodes, p.metal.k_w_mk));
            }
        }
        for r in 0..self.ring_count() {
            let k = if r < self.inner {
                p.metal.k_w_mk
            } else if r < self.inner + self.shell {
                p.liner.k_w_mk
            } else {
                p.base.k_w_mk
            };
            for j in 0..2 * self.n {
                let nodes = std::array::from_fn(|a| self.ring(2 * r + a % 3, 2 * j + a / 3));
                result.push((nodes, k));
            }
        }
        result
    }
}

impl Mesh {
    pub fn transpose_xy(&self, index: usize) -> usize {
        let id = index % self.transpose.len();
        index - id + self.transpose[id]
    }

    pub fn build(g: Geometry, p: Phases, n: usize, nz: usize, h: f64) -> Result<Self> {
        let section = Section {
            n,
            inner: if g.aspect > 0.0 { n } else { n.div_ceil(2) },
            shell: if g.core_ratio < 1.0 { n } else { 0 },
            core_power: if g.aspect > 0.0 { 3 } else { 2 },
        };
        let stride = section.size();
        let mut points = Vec::with_capacity(stride * (2 * nz + 1));
        for k in 0..=2 * nz {
            let u = 1.0 - graded(2 * nz - k, nz, 3);
            // 以圆心角参数化，侧壁与端面接近相切时仍能分辨接触圆。
            let (z, r) = if g.aspect > 0.0 {
                let angle = u * g.aspect.asin();
                let z = if k == 2 * nz {
                    h
                } else {
                    g.outer_ratio * angle.sin()
                };
                (z, g.outer_ratio * angle.cos())
            } else {
                (h * u, g.outer_ratio)
            };
            ensure!(
                z.is_finite() && r > 0.0 && r < 1.0,
                "单胞的高度或界面半径超出浮点范围"
            );
            section.append_points(&mut points, g.core_ratio * r, r, z);
            // 截球的端面接近球极时，若把等参层强制铺平，内部单元会随
            // 侧壁近乎水平地滑移。轴上按弧参数分层，向外平滑过渡到球面。
            // 固定上下端面与全部相界面，避免改变接触圆和外侧单元。
            if g.aspect > 0.0 && k != 0 && k != 2 * nz {
                let start = k * stride;
                let end = start + section.ring(2 * section.inner, 0);
                let sag = z - h * u;
                for [x, y, z_node] in &mut points[start..end] {
                    let lambda2 = (*x / r).powi(2) + (*y / r).powi(2);
                    // 有理权重使位移在轴上等于弓高，在球面降到零。
                    // 以弓高与局部半径之比调节过渡宽度，避免挤压外圈。
                    let blend = (1.0 - lambda2) / (1.0 - lambda2 + lambda2 * sag / r);
                    *z_node = z - blend * sag;
                }
            }
        }
        let quads = section.quads(p);
        let mut elements = Vec::with_capacity(quads.len() * nz);
        for k in 0..nz {
            for &(face, material) in &quads {
                let nodes = std::array::from_fn(|a| face[a % 9] + (2 * k + a / 9) * stride);
                elements.push(Element { nodes, k: material });
            }
        }
        Ok(Self {
            points,
            elements,
            h,
            transpose: section.transpose(),
        })
    }
}
