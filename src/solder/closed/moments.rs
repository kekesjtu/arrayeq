//! 由相切球链的多极和得到两个方向的端点矩。全是无量纲的几何常数。
//! 编译期间只做标量求和，不读取参考算例，不求解球链线性系统。

use super::{ZETA3, ZETA5};

pub(super) struct Moments {
    pub transverse: f64,
    pub transverse_slope: f64,
    pub shift: f64,
    pub shift_slope: f64,
    pub variance: f64,
    pub first: f64,
    pub second: f64,
}

pub(super) const CHAIN: Moments = chain();

/// ζ(2j+1)，求和尾部不超过 512^(-2j)/(2j)。这里只需要 j=2..63。
const fn odd_zeta() -> [f64; 64] {
    let mut sums = [0.0; 64];
    let mut n = 512;
    while n >= 2 {
        let x = 1.0 / n as f64;
        let mut p = x * x * x * x * x;
        let mut j = 3;
        while j < 64 {
            p *= x * x;
            sums[j] += p;
            j += 1;
        }
        n -= 1;
    }
    let mut j = 3;
    while j < 64 {
        sums[j] += 1.0;
        j += 1;
    }
    sums[2] = ZETA5;
    sums
}

const fn chain() -> Moments {
    let zeta = odd_zeta();
    // n=3,5,...,63。u_n = W_n1 / (2+1/n)，W_n1 按 2^(-n) 衰减。
    let mut u = [0.0; 32];
    let mut n = 3_usize;
    while n <= 63 {
        let w = (n + 1) as f64 * zeta[n.div_ceil(2)] / (1_u128 << (n + 1)) as f64;
        u[n / 2] = w / (2.0 + 1.0 / n as f64);
        n += 2;
    }
    let (mut m0, mut m1, mut m2) = (0.0, 0.0, 0.0);
    let (mut q, mut dq, mut a, mut da) = (0.0, 0.0, 0.0, 0.0);
    n = 3;
    while n <= 63 {
        let d = 2.0 + 1.0 / n as f64;
        let r = n as f64 / (n + 1) as f64;
        let v = u[n / 2];
        let mut residual = v;
        // 面内方位数 1。反射权重中的根号成对出现，合并成 n/(n+1)。
        let qn = 0.5 * r * d * v * v;
        let an = 0.5 * r * (2.0 - d) * v * v;
        q += qn;
        dq -= (2 * n + 4) as f64 * qn;
        a += an;
        da -= (2 * n + 4) as f64 * an;
        let mut m = 3;
        while m <= 63 {
            let w = super::binomial(n + m, n) * zeta[(n + m) / 2] / (1_u128 << (n + m)) as f64;
            let term = w * u[m / 2];
            residual -= term;
            let pair = v * r * term * m as f64 / (m + 1) as f64;
            a += pair;
            da -= (2 * (n + m) + 5) as f64 * pair;
            m += 2;
        }
        // 厚向方位数 0。
        m0 += d * v * v;
        m1 += residual * v;
        m2 += residual * residual / d;
        n += 2;
    }

    let x0 = (2.0 - ZETA3) / 6.0;
    let var = m0 / 3.0;
    let c1 = m1 / m0 - var / x0;
    let c2 = m2 / m0 - 2.0 * m1 / (3.0 * x0) + (var / x0) * (var / x0);
    let log_scale = var / (6.0 * x0 * x0);
    let first = c1 - log_scale / 2.0;
    let second = (c2 - first * first - first * log_scale - log_scale * log_scale / 3.0) / first;
    Moments {
        transverse: 4.0 * q / 3.0,
        transverse_slope: 4.0 * dq / 3.0,
        shift: a / q,
        shift_slope: (da - a / q * dq) / q,
        variance: var,
        first,
        second,
    }
}
