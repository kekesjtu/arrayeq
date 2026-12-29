"""把单列矩、正方晶格和与接触内解投影到生产公式的有限基。"""

import math

import numpy as np
from axial import close_contact, single
from lateral import QT
from meridian import pi, shells
from numpy.polynomial.chebyshev import cheb2poly, chebval, chebvander
from scipy.fft import dct
from scipy.special import kve, roots_legendre, zeta


def roots(n):
    return 0.5 + 0.5 * np.cos(np.arange(0.5, n) * pi / n)


def geom(u):
    """u=t/(1+c) 从 0 单调至 1。"""
    return 2 * u / (1 + u * u), (1 - u * u) / (1 + u * u)


A = 1 / pi


def inner(u, n=96):
    """u=(1+πs)^-1，J(s)，其中 s=λ/c。"""
    u = np.asarray(u)
    x, w = roots_legendre(n)
    k = 4 * (1 + x)
    T = np.tanh(pi * k)
    b = u[..., None]
    integrand = T**3 * b / (k * b + A * (1 - b) * T)
    return (integrand @ (4 * w)) - np.log1p((8 / A - 1) * u)


def singular(c, lam):
    return -np.log(lam + A * c) + inner(c / (c + pi * lam))


def cosine(data, k=0):
    """第一类 Chebyshev 根插值。数值由解析反射矩在根上求值。"""
    v = np.asarray(data)
    out = dct(v, type=2, axis=k) / v.shape[k]
    out.swapaxes(0, k)[0] *= 0.5
    return out


def at(a, s):
    return chebval(2 * np.asarray(s) - 1, a)


def table2d(a):
    return cosine(cosine(a), 1)


def standalone(t, a):
    c = np.sqrt((1 + t) * (1 - t))
    m = 1 - t * t / 3
    rate = 2 * np.sum(a)
    # 抽出 G^-1 中的小接触奇性；直接由正反射矩求 m-G，避免薄层相消。
    return c * rate / (t**3 * (m - rate)) + m * c * np.log(c) / 4


def lattice_coefs(n=32, rings=7, orders=(0, 4, 8)):
    r, theta, w = shells(rings)
    z = 2 * pi / roots(n)[:, None]
    T = []
    for j in orders:
        norm = np.sqrt(2 * z / pi) * kve(j, z * r) * np.exp(z * (1 - r))
        T.append(norm @ (w * np.cos(j * theta)))
    return cosine(np.array(T).T)


def raw_ports(x, beta):
    # 对已知的矩做幂级数代入，可同时传入一组反差。
    b = np.asarray(beta)
    if len(x) <= 1024:
        return (np.power(b[..., None], np.arange(len(x))) @ x.reshape(len(x), -1)).reshape(
            b.shape + x.shape[1:]
        )
    block = 128
    padded = np.zeros((((len(x) + block - 1) // block) * block,) + x.shape[1:])
    padded[: len(x)] = x
    r = padded.reshape((-1, block) + x.shape[1:])
    coarse = (b[..., None] ** block) ** np.arange(len(r))
    fine = b[..., None] ** np.arange(block)
    return np.einsum(
        "...i,...j,ijK->...K", coarse, fine, r.reshape(len(r), block, -1), optimize=True
    ).reshape(b.shape + x.shape[1:])


def powers(x, axis):
    n = x.shape[axis]
    out = np.zeros_like(x)
    for j in range(n):
        u = np.zeros(j + 1)
        u[-1] = 1.0
        c = cheb2poly(u)
        v = out.swapaxes(0, axis)
        v[: j + 1] += np.multiply.outer(c, x.swapaxes(0, axis)[j])
    return out


def axial_tables():
    """两组 t 节点分别解析贯通项和近接触余量。"""
    shape, internal = [], []
    w = roots(36)
    for u in roots(32):
        t, _ = geom(u)
        a, x = single(t)
        shape.append(standalone(t, a))
        internal.append(raw_ports(x, 1 - (1 - w) ** 2))
    shape = cosine(shape)[:20].copy()
    # 固定条带解与圆盘扩散两个端值。
    e0 = 4 * zeta(3.0, 1.0) / pi**3 - at(shape, 0.0)
    e1 = pi / 6 - at(shape, 1.0)
    shape[:2] += [0.5 * (e0 + e1), 0.5 * (e1 - e0)]
    y = roots(28)
    lam = y**4
    beta = (1 - lam) / (1 + lam)
    bp = 1 - (1 - y) ** 2
    remainder, coupling = [], []
    for v in roots(20):
        t, _ = geom(1 - (1 - v) ** 2)
        c = math.sqrt((1 - t) * (1 + t))
        if c < 0.025:
            values, q = close_contact(t, np.r_[beta, bp])
            D = values[: len(y)]
            Q = q[len(y) :]
        else:
            a, x = single(t, angular=1)
            D = raw_ports(2 * np.cumsum(a[::-1])[::-1][1:], beta) / t**4
            Q = raw_ports(x[:, :2], bp)
        remainder.append(D - 2 * singular(c, lam))
        coupling.append(Q)
    u = roots(24)
    return {
        "SHAPE": powers(shape, 0),
        "LOCAL": powers(cosine(inner(u) / u**2)[:16], 0),
        "REMAINDER": powers(powers(table2d(remainder)[:20, :20], 0), 1)[:, :, None],
        "COUPLING": powers(powers(table2d(coupling)[:14, :14], 0), 1),
        "INTERNAL": powers(powers(table2d(internal)[:14, :8, 2:], 0), 1),
        "SQUARE": powers(lattice_coefs()[:16], 0),
    }


def stationary(n, sign):
    # 第 j 列为正交基函数的 Chebyshev 系数，常数以外的列有相同范数。
    a = np.eye(n)
    if sign == 0:
        return a
    i = np.arange(n)
    d = sign ** (i + 1) * i * i
    a[1, 1] = 0
    for j in range(2, n):
        a[:j, j] = -d[:j] * d[j] / (d[:j] @ d[:j])
        a[:, j] /= np.linalg.norm(a[:, j])
    return a


def transform(T, axis, A):
    return np.moveaxis(np.tensordot(A, np.moveaxis(T, axis, 0), axes=1), 0, axis)


def total_degree(C, n):
    # 三个轴与估计值一一对应 x=2t-1,y=2u-1,z=2w-1。
    shape = tuple(min(k, n + 1) for k in C.shape)
    matrices = [stationary(k, s) for k, s in zip(shape, [-1, 0, 1])]
    P = C[: shape[0], : shape[1], : shape[2]].copy()
    for i, V in enumerate(matrices):
        P = transform(P, i, V.T)
    P[np.indices(P.shape).sum(axis=0) > n] = 0
    for i, V in enumerate(matrices):
        P = transform(P, i, V)
    return P


def to_power(A):
    for i, k in enumerate(A.shape):
        mat = np.zeros((k, k))
        for j, v in enumerate(np.eye(k)):
            q = cheb2poly(v)
            mat[: len(q), j] = q
        A = transform(A, i, mat)
    return A


def block(a, size=4):
    v = list(a)
    return v + [0.0] * (-len(v) % size)


def encode(t, b, y, n=16):
    """提取 F=(1−mβ/g_ret)/β，在两个端点导数约束下投影到总次数 n。"""
    f = (1 - (1 - t[:, None, None] ** 2 / 3) / y) / b
    c = cosine(cosine(cosine(f), 1), 2)
    P = to_power(total_degree(c, n))
    S = []
    for i in range(n, -1, -1):
        S.extend(block([P[i, j, s - j] for s in range(n - i + 1) for j in range(s + 1)]))
    return S


def radau_matrix(x):
    W = np.ones(len(x))
    W[0] = 0.5
    C = chebvander(x, len(x) - 1).T * (W * 2 / W.sum())
    C[0] *= 0.5
    return C


def anchors(t, a, b, K):
    """六个间隙锚面上的余弦 Radau 变换，消去端点的一阶导数。"""
    X = radau_matrix(2 * t / (QT + (1 - QT) * t) - 1)
    Z = radau_matrix(1 - 2 * np.sqrt(1 - b))
    f = math.pi / 4 / (1 + a * a)
    m = 1 - t * t / 3
    p = f[None, :, None] * m[:, None, None]
    F = (1 - b * p * (K + 1) / (K - 1)) / b
    A = np.einsum("ir,raj,kj->aik", X, F, Z, optimize=True)
    # 消去导数残差，不改变两端点函数值。T_n 减去同奇偶性的 T_0 或 T_1。
    for j, sgn in [(1, -1), (2, 1)]:
        Y = A.swapaxes(0, j)
        q = len(Y) - 1
        i = np.arange(len(Y))
        dp = ((sgn + 0.0) ** (i + 1) * i * i) @ Y.reshape(len(i), -1)
        dd = dp.reshape(Y.shape[1:]) / (sgn ** (q + 1) * (q * q - q % 2))
        Y[q] -= dd
        Y[q % 2] += dd
    return A
