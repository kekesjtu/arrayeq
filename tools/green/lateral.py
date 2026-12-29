"""X16 常规区和窄隙参考面上的 Green 响应。ref=1 提高截断阶，用于独立点核对。"""

import math

import numpy as np
from lattice import response, translation
from meridian import Rule, pi
from rings import ColumnN, log_i_w, operators
from scipy.special import gammaln

D_LIMIT = 0.997
ZMAX = 1 - (1 - D_LIMIT**2) ** 0.25
GAPS = 0.02 * 2.0 ** (0.5 * np.arange(6))
QT = 0.4


def moments(t, n, a, rule, steps):
    col = ColumnN(t, rule)
    L = operators(col, a)
    return np.stack([col.shape(2 * j + 1, n, steps, L[j].__matmul__) for j in range(a)], axis=1)


def adjusted(mom, beta):
    v = 4 * beta / (3 + beta)
    p = 1.5 * v * v ** np.arange(len(mom))
    mat = np.einsum("i,ijmn->jmn", p, mom, optimize=True)
    return (mat + mat.swapaxes(1, 2)) * 0.5


def dims(t, d, ref=0):
    # 横向指数因子与零高度的平移半径给出的截断尺度。
    alpha = math.acosh(1 / d)
    a = math.ceil((4.65 + 1.3 * ref) / alpha) + 2
    n = math.ceil((7.2 + 2.1 * ref) * t / (pi * alpha)) + 5
    return min(38 + 14 * ref, n), min(68 + 20 * ref, a)


def prepare(t, ref=0):
    n, a = dims(t, D_LIMIT, ref)
    p = max(7, math.ceil(n * 0.34)) + 2 * ref
    if t < 0.03:
        p = 4 + ref
    q = Rule(p, 14 + ref, 54 + 12 * ref, 2, 34 + 6 * ref, 2.8)
    return moments(t, n, a, q, 34 + 5 * ref)


def regular(t, ds, betas, ref=0):
    """返回 g_ret / β，保留三维节点的全部反差。"""
    M = prepare(t, ref)
    As = np.array([adjusted(M, b) for b in betas])
    data = np.empty((len(ds), len(betas)))
    for ix, d in enumerate(ds):
        n, a = dims(t, d, ref)
        B = translation(t, d, n, a, rings=4 + ref)
        for j, (A, b) in enumerate(zip(As, betas)):
            data[ix, j] = response(A[:a, :n, :n], B, tol=1e-14 if ref == 0 else 5.0e-16) / b
    return data


# 高角阶处截球与完整球的柱谐波散射之差很小。用球谐求和加速，
# 在更高的切换阶下复查误差，不把完整球近似用到低阶子空间。
def harmonics(t, n, j):
    nu = np.arange(1, n) * pi / t
    if n == 1:
        end = j
    else:
        center = math.hypot(nu[-1], j)
        end = int(center + 11 * math.sqrt(center) + 25)
    ell = np.arange(j, end + 1, 2)
    V = np.zeros((len(ell), n))
    V[0, 0] = np.exp(
        j * np.log(2.0) + gammaln(j + 1) - 0.5 * (np.log(2 * j * t) + gammaln(2 * j + 1))
    )
    x = nu[None, :]
    l1 = ell[:, None]
    li, W = log_i_w(x, j)
    p = li + x + 0.5 * np.log(W)
    scale = 0.5 * (math.log(2 / t) - gammaln(l1 + j + 1) - gammaln(l1 - j + 1))
    V[:, 1:] = np.exp(l1 * np.log(x) - p + scale)
    return ell, V


def sizes(t, a, ref):
    return (
        (0 if t == 0 else math.ceil((7.25 + 2.4 * ref) * t / (pi * a)) + 5) + 1,
        math.ceil((4.7 + 1.35 * ref) / a) + 2,
    )


def make(t, n, m, betas, ref):
    if t == 0.0:
        return np.tile(betas[:, None, None, None], (1, m, 1, 1))
    k = min(m, math.ceil((8 + 3 * ref) / t**2))
    p = max(5, math.ceil(0.31 * n)) + ref
    if t < 0.006:
        p = 3 + ref
    col = ColumnN(t, Rule(p, 14 + ref, 50 + 8 * ref, 2, 34 + 6 * ref, 2.8))
    L = operators(col, k)
    data = np.empty((len(betas), m, n, n))
    q = 4 * betas / (3 + betas)
    powers = 1.5 * q[:, None] ** np.arange(1, 36 + 5 * ref)
    for j in range(k):
        co = col.shape(2 * j + 1, n, powers.shape[1], L[j].__matmul__)
        B = (powers @ co.reshape(len(co), -1)).reshape(-1, n, n)
        data[:, j] = 0.5 * (B + B.swapaxes(1, 2))
    del L
    for j in range(k, m):
        ell, V = harmonics(t, n, 2 * j + 1)
        for i, b in enumerate(betas):
            factor = b * ell / (ell + (1 - b) * 0.5)
            data[i, j] = (V.T * factor) @ V
    return data


def dense(t, gaps, betas, ref=0):
    """返回 K=kx/kb。t=0 用二维线偶极级数。"""
    n, m = sizes(t, min(gaps), ref)
    A = make(t, n, m, betas, ref)
    data = np.empty((len(gaps), len(betas)))
    for ix, a0 in enumerate(gaps):
        d = 1 / math.hypot(1.0, a0)
        f = pi * d * d / 4
        N, M = sizes(t, a0, ref)
        B = translation(t, d, N, M, 4 + ref)
        for j, b in enumerate(betas):
            g = response(A[j, :M, :N, :N], B, tol=3.0e-15 / (10**ref))
            data[ix, j] = (1 + f * g) / (1 - f * g)
    return data
