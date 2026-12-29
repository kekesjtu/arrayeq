//! 厚向把焊料和基体的局部自由度各自消去，只在球面上匹配四个模式。

use super::{GL3, GL8, Region, dot, factor, forward};
use anyhow::{Result, ensure};
use std::f64::consts::FRAC_PI_4;

/// u=ξ/√[t(1+t)]，v=η√[(1+t)/t]。界面 u=v，中面 uv=1。
/// p 为 u 的双曲正弦反函数坐标。在接触圆附近按实际半径加密。
struct Chart {
    t: f64,
    scale: f64,
    angle: f64,
}

impl Chart {
    fn p(&self, u: f64) -> f64 {
        (self.scale * u).asinh() / self.angle
    }

    fn u(&self, p: f64) -> (f64, f64) {
        let phase = p * self.angle;
        (
            phase.sinh() / self.scale,
            phase.cosh() * (self.angle / self.scale),
        )
    }

    /// 界面模式为 (1-uv)p^j。基体侧乘 v/u，在端面 v=0 取零。
    /// 再乘 v-u 或 (v-u)² 的五个模式只影响各自材料内部。
    #[inline]
    fn integrate(&self, region: &mut Region<4>, point: [f64; 4], weight: f64, metal: bool) {
        let [u, v, p, dp] = point;
        let z = 1.0 - u * v;
        let (f, fu, fv) = if metal {
            (z, -v, -u)
        } else {
            (z * v / u, -v / (u * u), 1.0 / u - 2.0 * v)
        };
        let gu = (1.0 - self.t + self.t * u * u).sqrt();
        let gv = (1.0 + self.t - self.t * v * v).sqrt();
        let gap = v - u;
        let mut trace = [[0.0; 2]; 4];
        let mut local = [[0.0; 2]; 5];
        let mut prev = 1.0;
        for (i, mode) in trace.iter_mut().enumerate() {
            let power = prev * p;
            let du = fu * power + (i + 1) as f64 * f * prev * dp;
            let dv = fv * power;
            *mode = [gu * du, gv * dv];
            let value = f * power;
            if i < 3 {
                local[i] = [gu * (gap * du - value), gv * (gap * dv + value)];
            }
            if i < 2 {
                local[3 + i] = [
                    gu * gap * (gap * du - 2.0 * value),
                    gv * gap * (gap * dv + 2.0 * value),
                ];
            }
            prev = power;
        }
        region.add(trace, local, weight);
    }
}

/// 以单位温度梯度为背景场。用同一组球面模式计算有限反差和绝热侧壁
/// 两个响应的比值，绝热极限的幅值由独立的形状因子给出。
pub(super) fn fraction(d: f64, t: f64, lambda: f64) -> Result<f64> {
    let full = 1.0 - t * t / 3.0;
    let ball = super::super::isolated(t);
    if full - ball <= f64::EPSILON {
        return Ok(full);
    }
    let a = 1.0 + t;
    let c2 = (1.0 - t) * a;
    let axis = (t / a).sqrt();
    let scale = (t / (1.0 - t)).sqrt();
    let chart = Chart {
        t,
        scale,
        angle: scale.asinh(),
    };
    let mut s = Region::new();
    let mut m = Region::new();
    let mut load = [0.0; 4];

    // 焊料侧 0<u<1，u<v<min(1/u,1/axis)。在上限的切换点拆分。
    let split = chart.p(axis);
    for (start, end) in [(0.0, split), (split, 1.0)] {
        for (x, w) in GL8 {
            let p = start + (end - start) * x;
            let (u, du) = chart.u(p);
            let wu = w * du * (end - start);
            // 载荷中的公共因子在响应比值中相消。
            let mut f = wu * u * (1.0 - u * u).powi(2);
            for g in &mut load {
                f *= p;
                *g += f;
            }
            let width = u.recip().min(axis.recip()) - u;
            for (y, wy) in GL8 {
                chart.integrate(
                    &mut s,
                    [u, u + y * width, p, du.recip()],
                    wu * wy * width,
                    true,
                );
            }
        }
    }

    // 基体侧 0<v<1，v<u<min(1/v,u_wall)。方形外壁保留在积分限中。
    // 只取角向常数模式，两相能量均按单位角度计算。
    for (angle, wa) in GL3 {
        let wall2 = (d * (FRAC_PI_4 * angle).cos()).powi(-2);
        let h = wall2 + t * t - c2;
        let mid = (2.0 * a * t / (h + (h * h + 4.0 * c2 * t * t).sqrt())).sqrt();
        let split = chart.p(mid);
        for (start, end) in [(0.0, split), (split, 1.0)] {
            for (y, wy) in GL8 {
                let lo = start + (end - start) * y;
                let (v, dv) = chart.u(lo);
                let wall_u = ((wall2 / (1.0 - (axis * v).powi(2)) - c2) / (t * a)).sqrt();
                let width = chart.p(wall_u.min(v.recip())) - lo;
                let weight = wa * wy * dv * (end - start) * width;
                for (x, wx) in GL8 {
                    let p = lo + x * width;
                    let (u, du) = chart.u(p);
                    chart.integrate(&mut m, [u, v, p, du.recip()], weight * wx * du, false);
                }
            }
        }
    }

    let mut metal = s.condense()?;
    let base = m.condense()?;
    let q = forward(&factor(metal)?, load);
    for i in 0..4 {
        for j in 0..=i {
            metal[i][j] += lambda * base[i][j];
        }
    }
    let l = forward(&factor(metal)?, load);
    let ratio = dot(l, l) / dot(q, q);
    ensure!(
        ratio >= 0.0 && (1.0 - lambda) * ratio <= 1.0,
        "compact 厚向能量异常，请检查截球尺寸和材料反差"
    );
    Ok(full - (1.0 - lambda) * (full - ball) * ratio)
}
