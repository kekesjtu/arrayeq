"""G4 单列的奇镜像环核、弱奇性积式求积和两组反射矩。"""

import math

import numpy as np
import scipy.special as sp
from meridian import Meridian, Rule, gauss, pi
from scipy import signal


def ring(m, rr, h2):
    """1/(4π) ∫ cos(mφ) (1/D,1/D³)dφ，h2 是两子午点距离平方。"""
    b = h2 + 4 * rr
    w = h2 / b
    s = 1 / (pi * np.sqrt(b))
    a = s * sp.ellipkm1(w)
    b3 = s * sp.ellipe(1 - w) / h2
    if m == 0:
        return a, b3
    # 临近时用环谐递推，远离时用绝对收敛的超几何级数。
    ch = 1 + h2 / (2 * rr)
    logq = np.arccosh(ch)
    close = m * logq < 6.0
    N, D = np.empty_like(a), np.empty_like(a)
    old, d0, X, P = a[close], b3[close], ch[close], rr[close]
    new = X * old - b[close] / (2 * P) * (h2[close] * d0)
    d = X * d0 - old / (2 * P)
    for j in range(1, m):
        d = X * d - (j + 0.5) * new / P
        old, new = new, (2 * j * X * new - (j - 0.5) * old) / (j + 0.5)
    N[close] = new
    D[close] = d
    q = np.exp(-logq[~close])
    p = q / rr[~close]
    g = (0.5 * math.prod((i + 0.5) / (i + 1) for i in range(m))) * np.sqrt(p) * q**m
    N[~close] = g * sp.hyp2f1(0.5, m + 0.5, m + 1, q * q)
    D[~close] = g * (2 * m + 1) * p * sp.hyp2f1(1.5, m + 1.5, m + 1, q * q)
    return N, D


class Column(Meridian):
    """端面等温的奇延拓单列。"""

    def ports(self, m, n):
        """按方位谐波分开，返回 H 和焊料外法向导数。"""
        freq = pi / self.t * np.arange(1, n + 1)
        w = freq[None, :]
        y = w * self.r[:, None]
        e = np.exp(w * (self.r[:, None] - 1)) / sp.ive(m, w)
        val = e * sp.ive(m, y)
        der = e * sp.ive(m + 1, y)
        phase = (self.x**self.rule.power)[:, None] * (pi * np.arange(1, n + 1))
        sign = (-1.0) ** np.arange(1, n + 1)
        h = -val * np.sin(phase) * sign
        b = m * h + sign * (w * self.z[:, None] * val * np.cos(phase) - y * der * np.sin(phase))
        return h, b

    def _kernel(self, m, x, y, shifts):
        """x 为观测点。求和包括指定的球心与关于中面取反号的源。"""
        k, t = self.rule.power, self.t
        a, b = x**k, y**k
        r, s = self.radius(a), self.radius(b)
        dr = (t * t) * (a - b) * (2 - a - b) / (r + s)
        F, L = 0.0, 0.0
        for j, sign in shifts:
            dz = t * ((1 - sign - 2 * j) - a + sign * b)
            h2 = dr * dr + dz * dz
            n, g = ring(m, r * s, h2)
            F = F + sign * n
            L = L + sign * (n + ((4 * j * t * t) * ((1 - j) - a)) * g)
        return F, L

    def _tail(self, m, J, xz, yz):
        """中心距 2jt，j>J 的解析 Hurwitz ζ 加法定理尾项。"""
        N = self.rule.tail
        F, L = 0.0, 0.0
        X, Y = {}, {}
        for n in range(m + 1, N - m, 2):
            X[n] = sp.lpmv(m, n, xz) / float(math.factorial(n + m))
            Y[n] = sp.lpmv(m, n, yz) / float(math.factorial(n + m))
        for n, a in X.items():
            # 径向求导给出第二组系数，尾项未做任何最小二乘处理。
            p = 0.0
            q = 0.0
            for j, b in Y.items():
                if n + j > N:
                    break
                order = n + j
                u = (
                    -2
                    * math.factorial(order)
                    * sp.zeta(order + 1, J + 1)
                    / (2 * self.t) ** (order + 1)
                ) * b
                p = p + u
                q = q - (2 * j) * u
            F = F + a * p
            L = L + a * q
        return F, L

    def _close(self, m, x, panel, shifts):
        """端点和对数奇点附近的积式求积。对每个 Gauss 基函数积出一组权。"""
        n, k = self.rule.degree, self.rule.power
        lo, hi = self.edges[panel : panel + 2]
        s, w = gauss(self.rule.near)
        roots, weights = gauss(n)
        beta = (-1.0) ** np.arange(n) * np.sqrt(weights * roots * (1 - roots))
        f, kernel = 0.0, 0.0
        # 同一面片在目标处分成两段，邻接面片在最接近目标的一端聚点。
        mid = x.clip(lo, hi)
        for edge in (lo, hi):
            if np.all(mid == edge):
                continue
            h = edge - mid
            if self.c2 < 0.04:
                # 最近镜像到源圆环的法向距离除以子午弧长导数。
                width = 2 * x * self.radius(x**k) / k
                span = np.arcsinh(abs(h) / width)
                a = span * s**3
                y = mid + np.sign(h) * width * np.sinh(a)
                dy = width * span * 3 * s**2 * np.cosh(a)
            else:
                y = mid + h * s**4
                dy = abs(h) * 4 * s**3
            W = w * dy * (k * self.t) * y ** (k - 1)
            # 包含分段时极靠近目标处可能低于 double 的加法精度。
            y = np.where(y == x, np.nextafter(x, edge), y)
            diff = ((y - lo) / (hi - lo))[..., None] - roots
            exact = diff == 0
            nodal = beta / np.where(exact, 1.0, diff)
            nodal = np.where(np.any(exact, axis=2, keepdims=True), exact, nodal)
            card = nodal / nodal.sum(axis=2, keepdims=True)
            S, L = self._kernel(m, x, y, shifts)
            f += np.einsum("ij,ijk->ik", S * W, card)
            kernel += np.einsum("ij,ijk->ik", L * W, card)
        return f, kernel

    def integrator(self, m=0):
        """仅缓存重复积分权，不解离散方程。返回 Sg 与算子 L 的求积作用。"""
        t = self.t
        x, y = self.x[:, None], self.x[None, :]
        J = max(2, math.ceil(self.rule.span / t))
        near = [(0, 1), (0, -1), (1, -1)]
        far = [(j, sgn) for j in range(-J, J + 1) for sgn in (1, -1) if (j, sgn) not in near]
        F, L = self._kernel(m, x, y, far)
        Fs, Ls = self._tail(m, J, self.z[:, None], self.z[None, :])
        F = (F + Fs) * self.w
        L = (L + Ls) * self.w
        p, n = len(self.edges) - 1, self.rule.degree
        for i in range(p):
            rows = slice(i * n, (i + 1) * n)
            for j in range(p):
                cols = slice(j * n, (j + 1) * n)
                if abs(i - j) <= 1:
                    s, kernel = self._close(m, x[rows], j, near)
                else:
                    s, kernel = self._kernel(m, x[rows], y[:, cols], near)
                    s, kernel = s * self.w[cols], kernel * self.w[cols]
                F[rows, cols] += s
                L[rows, cols] += kernel
        return F @ self.z, L.__matmul__

    def moments(self, m=0, n=1, count=64):
        """第 j 个反射矩由对 L^j F 和 L^j H 的标量积分组成。"""
        h, b = self.ports(m, n)
        v, apply = self.integrator(m)
        z = np.column_stack((v, h)) if m == 0 else h
        obs = (
            np.column_stack((self.zw, b * self.w[:, None] * (2 / self.t)))
            if m == 0
            else b * self.w[:, None] * (2 / self.t)
        )
        out = np.empty((count, z.shape[1], z.shape[1]))
        for j in range(count):
            out[j] = obs.T @ z
            if j + 1 < count:
                z = apply(z)
        return out


def single(t, angular=2):
    """返回 a_j 及 [Q₁,Q₂,Y⁽⁰⁾,Y⁽⁴⁾] 的矩，角阶 4 只在内部响应表用到。"""
    c = math.sqrt((1 - t) * (1 + t))
    count = max(48, math.ceil(48 / math.acos(t)))
    col = Column(t, Rule(7, 13, 80) if c < 0.035 else Rule(5, 11, 52))
    base = col.moments(0, 2, count)
    blocks = [base[:, 1:, 1:]]
    if angular == 2:
        blocks.append(col.moments(4, 2, count))
    v = np.arange(1, 3) * pi / t
    s = sp.ive(4 * np.arange(angular)[:, None], v) * np.sqrt(2 * pi * v)
    q = base[:, 0, 1:] * s[0] / t
    X = t * np.array(blocks) * s[:, None, :, None] * s[:, None, None, :]
    X = (X + X.swapaxes(-1, -2)) * 0.5
    ix = np.triu_indices(2)
    return base[:, 0, 0], np.column_stack([q] + [M[:, ix[0], ix[1]] for M in X])


# 接触端所需的直接反射阶数 N 很大。先按步幅 4 拆分，再将每组有限和
# 改写为衰减的第二类 Chebyshev 递推。保留阶数来自二项式尾估计。
def horizon(K):
    # 对 P_j(x)≤j+1，切比雪夫尾的绝对误差由二项式尾控制。
    return min(K + 1, math.ceil(2 * math.sqrt(K * math.log(4.0 * (K + 1) ** 3 * 1e16))))


def damped_moments(col, J, stride):
    f, apply = col.integrator()
    w = col.zw
    h, _ = col.ports(0, 2)
    v = np.arange(1, 3) * pi / col.t
    s = np.sqrt(2 * pi * v) * sp.ive(0, v)
    f = np.column_stack((f, h * (s / col.t)))
    out = np.empty((J, stride) + f.shape[1:])
    prev = np.zeros_like(f)
    for j in range(J):
        temp = f
        for offset in range(stride):
            out[j, offset] = w @ temp
            if offset + 1 < stride:
                temp = apply(temp)
        prev, f = temp, apply(2 * temp - prev)
    return out


def hit(K, J):
    # h_{j,K}=[z^K](1-√(1-z))^j。由首项和相邻项之比构造。
    i = np.arange(1, J - 1, dtype=float)
    h = np.zeros(J)
    # 先取任意正倍数，再用 ∑(j+1)h_{j,K}=1 归一，避免大参数 Γ 比值的相消。
    h[1] = 1.0
    h[2:] = h[1] * np.cumprod((2 * (i + 1) * (K - i)) / (i * (2 * K - i - 1)))
    return h / (h @ np.arange(1.0, J + 1))


def suffix(z, v):
    # 正向几何求和，按下标从尾到首。
    return signal.lfilter([1.0], [1.0, -z], v[..., ::-1], axis=-1)[..., ::-1]


def weights(K, J, beta):
    """返回 b_j(1), b_j(β), (b_j(1)-b_j(β))/(1-β)。
    K 为最高反射次数，J 为实际保留的衰减多项式数量。"""
    beta = np.atleast_1d(beta)
    h = hit(K, min(K + 1, 3 * J))
    B = suffix(1.0, suffix(1.0, h))
    B[0] = 1.0
    j = np.arange(J)
    V, D = [], []
    for b in beta:
        gap = 1 - b
        s = math.sqrt(gap)
        if b == 0 or K * math.log(b) < -72.0:
            v = (b / (1 + s)) ** j
            u = (B[:J] - v) / gap
        else:
            power = math.exp(K * math.log(b))
            z = suffix((1 + s) / b, suffix(1 / (1 + s), power * h))
            z[0] = 1.0
            v = z[:J]
            if gap * K > 0.02:
                u = (B[:J] - v) / gap
            else:
                hsum = K + 1 if b == 1 else -math.expm1((K + 1) * math.log(b)) / gap
                u = suffix(1.0, suffix(1.0, hsum * h - z))[:J]
                u[0] = 0.0
        V.append(v)
        D.append(u)
    return B[:J], np.array(V), np.array(D)


def close_contact(t, beta):
    """c<0.025，给出 D_j 的和及 Q 通道。"""
    col = Column(t, Rule(7, 13, 80))
    stride = 4
    N = max(48, math.ceil(48 / math.acos(t)))
    K = math.ceil(N / stride) - 1
    J = horizon(K)
    M = damped_moments(col, J, stride)
    a = M[:, :, 0]
    u, V, D = weights(K, J, beta**stride)
    P = beta[:, None] ** np.arange(stride)
    H = np.cumsum(P, axis=1)
    R = u @ a
    d = (H - P) @ R + H[:, -1] * np.sum((D @ a) * P, axis=1)
    q = np.einsum("ij,il,jlq->iq", V, P, M[:, :, 1:], optimize=True)
    return 2 * d / t**4, q
