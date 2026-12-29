"""X16 高度偶延拓。批量生成奇角阶核和每一维子午积分作用的权重。"""

import math

import numpy as np
import scipy.special as sp
from meridian import Meridian, gauss, pi


def partial_log_k(x, m):
    """log(exp(x) K_j(x))，j 从 0 到 m。"""
    out = np.empty((m + 1,) + x.shape)
    a = sp.kve(0, x)
    out[0] = np.log(a)
    ratio = sp.kve(1, x) / a
    for k in range(1, m + 1):
        out[k] = out[k - 1] + np.log(ratio)
        ratio = (2 * k) / x + 1 / ratio
    return out


def log_i_w(x, j):
    """所用范围内的缩放 I 与柱面导纳。x 和 j 可广播。"""
    x, j = np.broadcast_arrays(x, j)
    i = sp.ive(j, x)
    k = sp.kve(j, x)
    good = (i > 1.0e-280) & np.isfinite(k)
    li = np.zeros_like(x, dtype=float)
    w = np.zeros_like(li)
    li[good] = np.log(i[good])
    w[good] = 1.0 / (i[good] * k[good])
    if not np.all(good):
        v = x[~good]
        order = j[~good]
        li[~good] = (
            order * np.log(v * 0.5)
            - sp.gammaln(order + 1)
            - v
            + np.log(sp.hyp0f1(order + 1, v * v / 4))
        )
        values, indices = np.unique(v, return_inverse=True)
        top = int(order.max())
        if top * len(values) < 3_000_000:
            logs = partial_log_k(values, top)[order, indices]
        else:
            a = sp.kve(0, v)
            logs = np.log(a)
            ratio = sp.kve(1, v) / a
            for k0 in range(1, top + 1):
                logs += np.where(k0 <= order, np.log(ratio), 0.0)
                ratio = 2 * k0 / v + 1 / ratio
        w[~good] = np.exp(-li[~good] - logs)
    return li, w


class ColumnN(Meridian):
    """上下端面的 Neumann 镜像同号，球带只用奇角阶。"""

    def tail(self, m, J, xz, yz):
        N = self.rule.tail
        L = np.zeros((xz.size, yz.size))
        for i in range(m, N - m + 1, 2):
            a = sp.lpmv(m, i, xz) / float(math.factorial(i + m))
            p = 0.0
            for j in range(m, N - i + 1, 2):
                h = i + j
                b = sp.lpmv(m, j, yz) / float(math.factorial(j + m))
                p = (
                    p
                    - (4 * j * math.factorial(h) * sp.zeta(h + 1, J + 1) / (2 * self.t) ** (h + 1))
                    * b
                )
            L += a * p
        return L

    def ports_n(self, j, n):
        """H/sqrt(W) 和其内法向迹，第一列 n=0 为平面谐波。"""
        h = np.empty((len(self.x), n))
        deriv = np.empty_like(h)
        r = self.r[:, None]
        h[:, 0] = self.r**j / math.sqrt(2 * j)
        deriv[:, 0] = j * h[:, 0]
        if n > 1:
            ns = np.arange(1, n)
            v = ns * pi / self.t
            p = v * r
            phase = pi * (self.x**self.rule.power)[:, None] * ns
            co, si = np.cos(phase) * (-1.0) ** ns, -np.sin(phase) * (-1.0) ** ns
            li, w = log_i_w(v, j)
            y = sp.ive(j, p)
            y1 = sp.ive(j + 1, p)
            if li.min() < -580.0:
                lip, _ = log_i_w(p, j)
                lp1, _ = log_i_w(p, j + 1)
                val = np.exp(lip - li + v * (r - 1)) * np.sqrt(2 / w)
                dd = j * val + p * val * np.exp(lp1 - lip)
            else:
                mult = np.exp(v * (r - 1) - li) * np.sqrt(2 / w)
                val = mult * y
                dd = mult * (j * y + p * y1)
            h[:, 1:] = val * co
            deriv[:, 1:] = dd * co - (self.z[:, None] * v) * val * si
        return h, deriv

    def shape(self, j, n, steps, apply):
        h, der = self.ports_n(j, n)
        left = der.T * (self.w / self.t)
        co = np.empty((steps, n, n))
        for m in range(steps):
            co[m] = left @ h
            if m + 1 < steps:
                h = 0.25 * h + 0.75 * apply(h)
        return co


def kernel_odd(r, s, h2, c, a):
    """返回 j=1,3,...,2a-1 的 (N_j + c D_j)。c 沿镜像观测高度而变。"""
    rs = np.broadcast_to(r * s, h2.shape).ravel()
    h = h2.ravel()
    wfac = np.broadcast_to(c, h2.shape).ravel()
    phi = 1 + h / (2 * rs)
    x = 2 * np.arcsinh(np.sqrt(h / (4 * rs)))
    u = h + 4 * rs
    p = h / u
    pref = 1 / (pi * np.sqrt(u))
    n0 = sp.ellipkm1(p) * pref

    def from_pair(j, old, new, mask):
        return new + wfac[mask] * (j - 0.5) * (old - phi[mask] * new) / (
            h[mask] * (1 + h[mask] / (4 * rs[mask]))
        )

    out = np.zeros((a, h.size))
    # 对 m x<4 的整组点使用前向递推。更远的点按 x 的二倍区间分组，
    # 对高于目标约 exp(-44) 的阶数截断，再用向后比值递推。
    top = 2 * a - 1
    p0 = np.flatnonzero(top * x < 4)
    if len(p0):
        X = phi[p0]
        old = n0[p0]
        new = X * old - u[p0] * pref[p0] * sp.ellipe(1 - p[p0]) / (2 * rs[p0])
        for j in range(1, top + 1):
            if j % 2:
                out[j // 2, p0] = from_pair(j, old, new, p0)
            old, new = new, (2 * j * X * new - (j - 0.5) * old) / (j + 0.5)
    xmin = 4 / top
    while xmin < min(50, x.max() + 1.0e-20):
        hi = 2 * xmin
        pp = np.flatnonzero((xmin <= x) & (x < hi))
        if len(pp):
            maxj = min(top, math.ceil(47 / xmin))
            X = 2 * phi[pp]
            N = np.empty((maxj + 1, len(pp)))
            rat = 0.0
            # 尾部抑制至少 exp(-40)，起点取零不会放大主解。
            for j in range(maxj + math.ceil(22 / xmin), 0, -1):
                rat = (j - 0.5) / (j * X - (j + 0.5) * rat)
                if j <= maxj:
                    N[j] = rat
            N[0] = n0[pp]
            np.cumprod(N, axis=0, out=N)
            for j in range(1, maxj + 1, 2):
                out[j // 2, pp] = from_pair(j, N[j - 1], N[j], pp)
        xmin = hi
    return out.reshape((a,) + h2.shape)


def shift_kernel(col, x, y, shifts, a):
    h, t = col.rule.power, col.t
    u, v = x**h, y**h
    r, s = col.radius(u), col.radius(v)
    dr = (t * t) * (u - v) * (2 - u - v) / (r + s)
    total = 0.0
    for j, sign in shifts:
        dz = t * ((1 - sign - 2 * j) - u + sign * v)
        h2 = dr * dr + dz * dz
        total = total + kernel_odd(r, s, h2, 4 * j * t * t * ((1 - j) - u), a)
    return total


def near_weights(col, rows, panels):
    """将近面片和观测点按行配对，返回节点及其多项式基权。"""
    k, n = col.rule.power, col.rule.degree
    x = col.x[rows, None]
    lo, hi = col.edges[panels, None], col.edges[panels + 1, None]
    s, w = gauss(col.rule.near)
    roots, weight = gauss(n)
    beta = (-1.0) ** np.arange(n) * np.sqrt(weight * roots * (1 - roots))
    mid = np.clip(x, lo, hi)
    for edge in [lo, hi]:
        use = np.flatnonzero((mid != edge)[:, 0])
        if not len(use):
            continue
        obs = x[use]
        left = lo[use]
        wid = hi[use] - left
        h = edge[use] - mid[use]
        if col.c2 < 0.04:
            width = 2 * obs * col.radius(obs**k) / k
            span = np.arcsinh(abs(h) / width)
            a = span * s**3
            y = mid[use] + np.sign(h) * width * np.sinh(a)
            dy = width * span * 3 * s**2 * np.cosh(a)
        else:
            y = mid[use] + h * s**4
            dy = abs(h) * 4 * s**3
        W = w * dy * (k * col.t) * y ** (k - 1)
        y = np.where(y == obs, np.nextafter(obs, edge[use]), y)
        diff = ((y - left) / wid)[..., None] - roots
        exact = diff == 0
        nodal = beta / np.where(exact, 1.0, diff)
        nodal = np.where(np.any(exact, axis=2, keepdims=True), exact, nodal)
        yield rows[use], panels[use], obs, y, nodal * (W / nodal.sum(axis=2))[..., None]


def operators(col, a):
    """缓存 L_N 对奇方位阶的标量求积权，无全局方程或谱分解。"""
    t = col.t
    N = len(col.x)
    n = col.rule.degree
    J = max(2, math.ceil(col.rule.span / t))
    near = [(0, 1), (0, -1), (1, -1)]
    far = [(i, j) for i in range(-J, J + 1) for j in (1, -1) if (i, j) not in near]
    z = col.x
    L = np.zeros((a, N, N))
    for j in range(a):
        L[j] = col.tail(2 * j + 1, J, col.z[:, None], col.z[None, :]) * col.w
    # 低角阶负责所有远镜像，角阶尾以 exp(-47) 限制。
    for i, s in far:
        h = abs(2 * i * t) - t * (1 + int(s < 0 or i < 0))
        if abs(i) == 1:
            h = t
        h = max(h, t)
        mx = min(a, 1 + int(24 / (2 * np.arcsinh(h / 2))))
        L[:mx] += shift_kernel(col, z[:, None], z[None, :], [(i, s)], mx) * col.w
    idx = np.arange(N)
    x, y = np.where(np.abs(idx[:, None] // n - idx[None, :] // n) > 1)
    if x.size:
        L[:, x, y] += shift_kernel(col, z[x], z[y], near, a) * col.w[y]
    rows, pns = np.where(abs(idx[:, None] // n - np.arange(N // n)[None, :]) <= 1)
    for r, p, X, Y, G in near_weights(col, rows, pns):
        K = shift_kernel(col, X, Y, near, a)
        W = np.einsum("mir,irj->mij", K, G)
        L[:, r[:, None], p[:, None] * n + np.arange(n)] += W
    return L
