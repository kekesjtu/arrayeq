"""X16 去除偶极自作用的正方晶格返回量。各模态分块作用，不组装三维单胞。"""

import math

import numpy as np
import scipy.special as sp
from meridian import pi, shells
from rings import log_i_w, partial_log_k


def square_s(m):
    """正方格 S_4,...,S_4m。用 Eisenstein 递推。"""
    v = np.zeros(m + 1)
    if m:
        v[1] = 3 * sp.gamma(0.25) ** 8 / (960 * pi**2)
    for k in range(2, m + 1):
        v[k] = 6 * np.sum(v[1:k] * v[1:k][::-1]) / ((4 * k - 2) * (4 * k - 3) - 12)
    i = np.arange(m + 1)
    return v / (4 * i - 1)


def planar(d, a):
    j = 2 * np.arange(a) + 1
    L = j[:, None] + j[None, :]
    x = (
        sp.gammaln(L)
        - sp.gammaln(j + 1)[:, None]
        - sp.gammaln(j + 1)[None, :]
        + L * math.log(d / 2)
    )
    out = np.sqrt(j[:, None] * j[None, :]) * np.exp(x) * np.where(L % 4, 0, square_s(a)[L // 4])
    return out


def translation(t, d, n, a, rings=5):
    """B' 的高度切片。默认先剔除条件收敛的零高度偶极自项。"""
    result = np.zeros((n, a, a))
    if d == 0.0:
        return result
    result[0] = planar(d, a)
    if n == 1:
        return result
    j = 2 * np.arange(a) + 1
    v = np.arange(1, n)[:, None] * pi / t
    h = j[:, None] + j[None, :]
    k = abs(j[:, None] - j[None, :])
    li, w = log_i_w(v, j[None, :])
    gs = li + 0.5 * np.log(w)
    rho, angle, cnt = shells(rings)
    X = 2 * v * rho / d
    # 双项中只有一项为 4 的倍数。近邻在大阶时也用对数求积。
    near = partial_log_k(X[:, 0], 4 * a)
    harmonic = np.where(h % 4 == 0, h, k)
    table = np.empty((n - 1, a + 1))
    for ix in range(a + 1):
        r = 4 * ix
        offset = 2 * v - X
        ref = near[r]
        lattice = np.full(n - 1, 4.0)
        if rings > 0 and len(rho) > 1 and r < 160:
            ext = X[:, 1:]
            raw = sp.kve(r, ext)
            logval = np.where(np.isfinite(raw), np.log(raw), 0)
            miss = ~np.isfinite(raw)
            if miss.any():
                logval[miss] = partial_log_k(ext[miss], r)[-1]
            lattice += np.exp(logval - ref[:, None] + X[:, 0:1] - ext) @ (
                cnt[1:] * np.cos(r * angle[1:])
            )
        table[:, ix] = ref + offset[:, 0] + np.log(lattice)
    result[1:] = np.exp(gs[:, :, None] + gs[:, None, :] + table[:, harmonic // 4])
    return result


def response(A, B, tol):
    """以 A 半内积的共轭梯度递推，计算 eᵀ A (I−B'A)⁻¹ e。"""
    z = np.zeros(B.shape[:2])
    z[0, 0] = 1.0

    def mat(X):
        return np.einsum("aij,ja->ia", A, X)

    w = mat(z)
    value = 0.0
    err = float(np.sum(z * w))
    first = err
    p = w
    direction = z.copy()
    for _ in range(260):
        v = np.einsum("nij,nj->ni", B, p)
        den = np.sum(p * (direction - v))
        if den <= 0 or not np.isfinite(den):
            raise ArithmeticError("方阵返回级数遇到非正分母")
        alpha = err / den
        value += alpha * err
        z = z - alpha * (direction - v)
        w = mat(z)
        residual = float(np.sum(z * w))
        if residual <= first * tol:
            return value
        ratio = residual / err
        direction = z + ratio * direction
        p = w + ratio * p
        err = residual
    raise ArithmeticError("方阵返回级数未在 260 步内达到残差要求")
