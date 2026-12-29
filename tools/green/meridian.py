"""G4 与 X16 离线制表共用的子午线坐标、Gauss 节点和方阵壳层。"""

import math
from dataclasses import dataclass
from functools import lru_cache

import numpy as np
import scipy.special as sp

pi = math.pi


@lru_cache(None)
def gauss(n):
    x, w = sp.roots_legendre(n)
    return (1 + x) / 2, w / 2


@lru_cache(None)
def shells(rings):
    # 0<=y<=x 的正方晶格，按真实的格距和极角计数。
    x, y = np.tril_indices(rings + 1)
    x, y = x[1:], y[1:]
    return (np.hypot(x, y), np.arctan2(y, x), np.where((y == 0) | (x == y), 4.0, 8.0))


@dataclass(frozen=True)
class Rule:
    panels: int = 5
    degree: int = 10
    near: int = 44
    power: int = 4
    tail: int = 34
    span: float = 2.75


class Meridian:
    """缓存的一维求积权供所有材料反差、多次积分共用。"""

    def __init__(self, t, rule=Rule()):
        if not 0.0 < t < 1.0:
            raise ValueError("单列投影要求 0 < t < 1")
        self.t, self.rule = t, rule
        self.c2 = (1 - t) * (1 + t)
        p, n, k = rule.panels, rule.degree, rule.power
        roots, weights = gauss(n)
        edges = np.linspace(0.0, 1.0, p + 1)
        # r 的跃变在 x ≍ (c/t)^(2/k)。沿它向内作二分而非统一加密。
        while edges[1] > 0.5 * (math.sqrt(self.c2) / t) ** (2 / k):
            edges = np.insert(edges, 1, 0.5 * edges[1])
        self.edges = edges
        delta = np.diff(edges)[:, None]
        self.x = (edges[:-1, None] + delta * roots).ravel()
        self.w = (delta * weights).ravel() * (k * t) * self.x ** (k - 1)
        self.z = t * (1 - self.x**k)
        self.r = self.radius(self.x**k)
        self.zw = self.z * self.w * (2 / t)

    def radius(self, a):
        return np.sqrt(self.c2 + self.t**2 * (2 - a) * a)
