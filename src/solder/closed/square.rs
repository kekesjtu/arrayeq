//! 方阵圆柱的多极反射按幂次合并，沿高度逐项解析积分。
//! 编译期生成首次回到偶极的多项式系数，运行时只求有限和。

use std::f64::consts::FRAC_PI_4;

const TERMS: usize = 64;
const GROUPS: usize = TERMS / 4;
const PAIRS: usize = GROUPS / 2;

// (4j-1)S_{4j} 由方形晶格 Weierstrass 函数的微分方程递推。
const fn lattice() -> [f64; GROUPS] {
    let mut c = [0.0; GROUPS];
    c[1] = 3.0 * 3.1512120021538976;
    let mut j = 2;
    while j < GROUPS {
        let mut sum = 0.0;
        let mut i = 1;
        while i < j {
            sum += c[i] * c[j - i];
            i += 1;
        }
        c[j] = 6.0 * sum / ((4 * j - 2) * (4 * j - 3) - 12) as f64;
        j += 1;
    }
    let mut i = 1;
    while i < GROUPS {
        c[i] /= (4 * i - 1) as f64;
        i += 1;
    }
    c
}

/// 从 (2i+1) 阶到 (2j+1) 阶，每次反射贡献 β 和 (D/p)^(4k)。
/// 只累计首次返回的路径，后续返回由标量幂级数相乘处理。
const fn returns() -> [[f64; PAIRS]; GROUPS] {
    let sums = lattice();
    let mut result = [[0.0; PAIRS]; GROUPS];
    const LEN: usize = 2 * GROUPS;
    let mut paths = [[0.0; LEN]; LEN];
    paths[0][0] = 1.0;
    let mut step = 1;
    while step <= 2 * PAIRS {
        let mut next = [[0.0; LEN]; LEN];
        let mut k = 1;
        while k < GROUPS {
            let mut i = 0;
            while i < 2 * k {
                let j = 2 * k - 1 - i;
                let weight =
                    super::binomial(4 * k - 1, 2 * i + 1) * sums[k] / (1_u64 << (4 * k)) as f64;
                let mut p = 0;
                while p + k < LEN {
                    next[j][p + k] += paths[i][p] * weight;
                    p += 1;
                }
                i += 1;
            }
            k += 1;
        }
        if step % 2 == 0 {
            let mut j = 1;
            while j < GROUPS {
                result[j][step / 2 - 1] = next[0][2 * j];
                j += 1;
            }
            next[0] = [0.0; LEN];
        }
        paths = next;
        step += 1;
    }
    result
}

const RETURNS: [[f64; PAIRS]; GROUPS] = returns();

/// 密排时按 q^j/j 的对数尾项补足。q 小时改用同一函数的级数，避免相消。
fn tail(last: f64, previous: f64, limit: f64) -> f64 {
    if last == 0.0 || previous == 0.0 {
        return 0.0;
    }
    let n = GROUPS as f64;
    let q = (n * last / ((n - 1.0) * previous)).min(limit);
    let mut remainder = 0.0;
    if q > 0.5 {
        remainder = -(-q).ln_1p();
        for j in 1..=GROUPS {
            remainder = remainder / q - 1.0 / j as f64;
        }
    } else {
        for j in (1..=32).rev() {
            remainder = q * (remainder + 1.0 / (n + j as f64));
        }
    }
    last * n * remainder
}

/// 圆片高次多极对偶极增量的相对贡献。两项均约去 2βπd²/4。
pub(super) fn excess(d: f64, t: f64, beta: f64) -> f64 {
    let d2 = d * d;
    let b = FRAC_PI_4 * beta;
    let b2 = beta * beta;
    let mut weights = [0.0; GROUPS];
    for j in 1..GROUPS {
        weights[j] = RETURNS[j].iter().rev().fold(0.0, |s, &p| (s + p) * b2);
    }
    let mut coefficients = [0.0; TERMS];
    coefficients[0] = 1.0;
    let mut sum = 0.0;
    let mut previous = 0.0;
    let mut last = 0.0;
    let mut moment = 1.0;
    let mut edge = 1.0;
    for j in 0..TERMS {
        if j > 0 {
            let mut a = b * coefficients[j - 1];
            for k in 1..=j / 4 {
                a += weights[k] * coefficients[j - 4 * k];
            }
            coefficients[j] = a;
        }
        edge *= 1.0 - t * t;
        let degree = 2.0 * (j + 1) as f64;
        moment = (edge + degree * moment) / (degree + 1.0);
        let term = coefficients[j] * moment;
        sum += term;
        if j >= TERMS - 4 {
            last += term;
        } else if j >= TERMS - 8 {
            previous += term;
        }
        moment *= d2;
        edge *= d2;
    }
    sum += tail(last, previous, d2.powi(4));

    // 仅偶极的高度平均值有反正切闭式。小参数时计算其正则余项。
    let q = b * d2;
    let v = t * t * q / (1.0 - q);
    let regular = if v < 1e-4 {
        1.0 / 3.0 - v * (1.0 / 5.0 - v * (1.0 / 7.0 - v / 9.0))
    } else {
        (1.0 - v.sqrt().atan() / v.sqrt()) / v
    };
    let dipole = (1.0 - t * t * regular / (1.0 - q)) / (1.0 - q);
    sum / dipole - 1.0
}
