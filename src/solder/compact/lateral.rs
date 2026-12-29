//! 面内取 T=x(1-q)。焊料中的 xq 由调和函数展开，能量只需球面和端面积分。
//! 基体用相邻镜像补足正方形边界和焊点间窄间隙，五个局部模式在界面上为零。

use super::{GL8, Matrix, Region, dot, factor, forward};
use anyhow::{Result, ensure};
use std::f64::consts::FRAC_PI_4;
use std::ops::{Add, Mul, Sub};

/// 随试函数一起计算三个空间偏导，避免在窄间隙中做差分。
#[derive(Clone, Copy)]
struct Field {
    value: f64,
    grad: [f64; 3],
}

const ONE: Field = Field {
    value: 1.0,
    grad: [0.0; 3],
};

impl Field {
    fn point([x, y, z]: [f64; 3]) -> [Self; 3] {
        [
            Self {
                value: x,
                grad: [1.0, 0.0, 0.0],
            },
            Self {
                value: y,
                grad: [0.0, 1.0, 0.0],
            },
            Self {
                value: z,
                grad: [0.0, 0.0, 1.0],
            },
        ]
    }

    fn inv(self) -> Self {
        let value = self.value.recip();
        Self {
            value,
            grad: self.grad.map(|v| -v * value * value),
        }
    }

    fn sqrt(self) -> Self {
        let value = self.value.sqrt();
        Self {
            value,
            grad: self.grad.map(|v| v * (0.5 / value)),
        }
    }
}

impl Add for Field {
    type Output = Self;
    fn add(self, b: Self) -> Self {
        Self {
            value: self.value + b.value,
            grad: std::array::from_fn(|i| self.grad[i] + b.grad[i]),
        }
    }
}

impl Sub for Field {
    type Output = Self;
    fn sub(self, b: Self) -> Self {
        Self {
            value: self.value - b.value,
            grad: std::array::from_fn(|i| self.grad[i] - b.grad[i]),
        }
    }
}

impl Mul<f64> for Field {
    type Output = Self;
    fn mul(self, b: f64) -> Self {
        Self {
            value: self.value * b,
            grad: self.grad.map(|v| v * b),
        }
    }
}

impl Mul for Field {
    type Output = Self;
    fn mul(self, b: Self) -> Self {
        let grad = std::array::from_fn(|i| self.grad[i].mul_add(b.value, self.value * b.grad[i]));
        Self {
            value: self.value * b.value,
            grad,
        }
    }
}

/// 焦点在 x=±1/h 的两反号点源，除以 x 后以偶次幂展开。
/// 去掉与常数和三阶调和场重合的两项。用有理化的余项避免稀疏阵列相消。
fn pole(x: Field, yz2: Field, h: f64) -> Field {
    let h2 = h * h;
    let x2 = x * x;
    let r2 = x2 + yz2;
    let a = ONE + x * h;
    let b = ONE - x * h;
    let u = ((a * a + yz2 * h2) * (b * b + yz2 * h2)).sqrt();
    let v = ((ONE + r2 * h2 + u) * 0.5).sqrt();
    let iu = (ONE + u).inv();
    let iv = (ONE + v).inv() * 0.5;
    let u0 = yz2 - x2;
    let u1 = (u0 * 2.0 + r2 * r2 * h2) * iu;
    let v1 = (r2 + u1) * iv;
    let u2 = (r2 * r2 - u0 * u1) * iu;
    let v2 = (u2 - yz2 * v1) * iv;
    let d1 = u1 + v1 + u1 * v1 * h2;
    let d2 = u2 + v2 + u1 * v1;
    ((u0 + yz2 * 0.5) * d1 - d2) * (u * v).inv()
}

fn trace([x, y, z]: [Field; 3], h: f64) -> [Field; 5] {
    let (xx, yy, zz) = (x * x, y * y, z * z);
    [
        ONE,
        xx - yy * 3.0,
        xx - zz * 3.0,
        xx * xx - xx * zz * 10.0 + zz * zz * 5.0,
        pole(x, yy + zz, h),
    ]
}

/// 两个镜像距球心 ±2l，给出对称的三维偶极径向因子。
fn image(p: Field, r2: Field, l: f64) -> Field {
    let inv_cube = |r: Field| {
        let q = r.inv();
        q * q.sqrt()
    };
    let a = r2 + ONE * (4.0 * l * l);
    let b = p * (4.0 * l);
    inv_cube(a - b) + inv_cube(a + b)
}

fn matrix_modes(point: [f64; 3], h: f64, b: f64, t: f64) -> ([Field; 5], [Field; 5]) {
    let [x, y, z] = Field::point(point);
    let yz = y * y + z * z;
    let r2 = x * x + yz;
    let inv = r2.inv();
    // 反演保持单位球上的迹。lift 在球面等于 1，在 x=b 等于 0。
    let lift = (ONE * (b * b) - x * x) * (ONE * (b * b - 1.0) + yz).inv() * inv;
    let boundary = trace([x * inv, y * inv, z * inv], h).map(|v| lift * v);
    let decay = ONE - inv;
    let bubble = lift * decay;
    let local = [
        bubble,
        bubble * decay,
        bubble * r2 * image(x, r2, b),
        bubble * r2 * image(y, r2, b),
        bubble * r2 * image(z, r2, t),
    ];
    (boundary, local)
}

pub(super) fn relative(d: f64, t: f64, lambda: f64) -> Result<f64> {
    let b = d.recip();
    let h = d / (1.0 + ((1.0 - d) * (1.0 + d)).sqrt());
    let arc = t.asin();
    let contact = ((1.0 - t) * (1.0 + t)).sqrt();
    let mut metal: Matrix<5> = [[0.0; 5]; 5];
    let mut interface: Matrix<5> = [[0.0; 5]; 5];
    let mut base = Region::new();
    for (v, wv) in GL8 {
        let (sin, cos) = (FRAC_PI_4 * v).sin_cos();
        let wall = b / cos;
        let weight = wv * FRAC_PI_4 * d * d / t;
        for (u, wu) in GL8 {
            let (z, r) = (arc * u).sin_cos();
            for (cx, cy) in [(cos, sin), (sin, cos)] {
                let point = [r * cx, r * cy, z];
                let sphere = trace(Field::point(point), h);
                let disk = trace(Field::point([contact * u * cx, contact * u * cy, t]), h);
                let ws = weight * wu * arc * r * point[0].powi(2);
                let wd = weight * wu * contact.powi(4) * u.powi(3) * cx * cx;
                let normal = sphere.map(|v| dot(v.grad, point));
                for i in 0..5 {
                    for j in 0..=i {
                        interface[i][j] += ws * sphere[i].value * sphere[j].value;
                        // 常数 q 的梯度严格为零。
                        if j > 0 {
                            metal[i][j] += 0.5
                                * (ws
                                    * (sphere[i].value * normal[j] + sphere[j].value * normal[i])
                                    + wd * (disk[i].value * disk[j].grad[2]
                                        + disk[j].value * disk[i].grad[2]));
                        }
                    }
                }
                let width = wall - r;
                for (s, w) in GL8 {
                    let radial = r + width * s * s;
                    let x = radial * cx;
                    let dv = weight * wu * arc * r * w * 2.0 * s * width * radial;
                    let (a, c) = matrix_modes([x, radial * cy, z], h, b, t);
                    base.add(a.map(|v| v.grad), c.map(|v| v.grad), dv * x * x);
                }
            }
        }
    }

    let outer = base.condense()?;
    let contrast = 1.0 - lambda;
    for i in 0..5 {
        for j in 0..=i {
            metal[i][j] += contrast * interface[i][j] + lambda * outer[i][j];
        }
    }
    let l = factor(metal)?;
    let a = forward(&l, interface.map(|r| r[0]));
    let c = forward(&l, outer.map(|r| r[0]));
    let response = dot(a, c);
    ensure!(
        response.is_finite() && response >= 0.0,
        "compact 面内能量异常"
    );
    Ok(1.0 + contrast * response)
}
