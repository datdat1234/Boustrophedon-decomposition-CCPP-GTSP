"""Kiểm định phi tham số (tự cài, không phụ thuộc scipy).

  * ``wilcoxon_signed_rank(a, b)`` : Wilcoxon signed-rank cho mẫu ghép cặp.
  * ``mann_whitney_u(a, b)``       : Mann-Whitney U cho hai mẫu độc lập.

Giá trị p hai phía tính theo xấp xỉ phân phối chuẩn (kèm hiệu chỉnh liên tục),
phù hợp khi n >= ~10; với n nhỏ hơn nên xem như tham khảo.
"""
from __future__ import annotations

import math
from typing import List, Sequence, Tuple


def _rank_ascending(values: Sequence[float]) -> List[float]:
    n = len(values)
    order = sorted(range(n), key=lambda i: values[i])
    ranks = [0.0] * n
    i = 0
    while i < n:
        j = i
        while j + 1 < n and abs(values[order[j + 1]] - values[order[i]]) <= 1e-12:
            j += 1
        avg = 0.5 * (i + j) + 1.0
        for k in range(i, j + 1):
            ranks[order[k]] = avg
        i = j + 1
    return ranks


def _two_sided_normal_p(z: float) -> float:
    return math.erfc(abs(z) / math.sqrt(2.0))


def wilcoxon_signed_rank(
    a: Sequence[float], b: Sequence[float]
) -> Tuple[float, float]:
    """Trả về ``(W, p)`` với ``W = min(W+, W-)`` và p hai phía (xấp xỉ chuẩn)."""
    d = [float(x) - float(y) for x, y in zip(a, b)]
    d = [di for di in d if abs(di) > 1e-12]
    n = len(d)
    if n == 0:
        return 0.0, 1.0
    ranks = _rank_ascending([abs(di) for di in d])
    w_plus = sum(ranks[i] for i in range(n) if d[i] > 0)
    w_minus = sum(ranks[i] for i in range(n) if d[i] < 0)
    W = min(w_plus, w_minus)
    mean = n * (n + 1) / 4.0
    sd = math.sqrt(n * (n + 1) * (2 * n + 1) / 24.0)
    if sd == 0:
        return W, 1.0
    z = (W - mean) / sd
    # hiệu chỉnh liên tục 0.5 theo hướng về mean
    z = (W - mean + (0.5 if W < mean else -0.5)) / sd
    return W, min(1.0, _two_sided_normal_p(z))


def mann_whitney_u(a: Sequence[float], b: Sequence[float]) -> Tuple[float, float]:
    """Trả về ``(U, p)`` hai phía (xấp xỉ chuẩn, hiệu chỉnh liên tục)."""
    a = list(map(float, a))
    b = list(map(float, b))
    n1, n2 = len(a), len(b)
    if n1 == 0 or n2 == 0:
        return 0.0, 1.0
    combined = a + b
    ranks = _rank_ascending(combined)
    rank_sum_a = sum(ranks[:n1])
    u1 = rank_sum_a - n1 * (n1 + 1) / 2.0
    u2 = n1 * n2 - u1
    U = min(u1, u2)
    mean = n1 * n2 / 2.0
    sd = math.sqrt(n1 * n2 * (n1 + n2 + 1) / 12.0)
    if sd == 0:
        return U, 1.0
    z = (U - mean + 0.5) / sd
    return U, min(1.0, _two_sided_normal_p(z))


def mean_ci95(values: Sequence[float]) -> Tuple[float, float, float, float]:
    """Trả về ``(mean, std, lo, hi)`` với khoảng tin cậy 95% (xấp xỉ t -> 1.96)."""
    xs = list(map(float, values))
    n = len(xs)
    if n == 0:
        return 0.0, 0.0, 0.0, 0.0
    m = sum(xs) / n
    if n == 1:
        return m, 0.0, m, m
    var = sum((x - m) ** 2 for x in xs) / (n - 1)
    sd = math.sqrt(var)
    half = 1.96 * sd / math.sqrt(n)
    return m, sd, m - half, m + half


def median_iqr(values: Sequence[float]) -> Tuple[float, float, float]:
    xs = sorted(map(float, values))
    n = len(xs)
    if n == 0:
        return 0.0, 0.0, 0.0

    def quantile(p: float) -> float:
        if n == 1:
            return xs[0]
        pos = p * (n - 1)
        lo = int(math.floor(pos))
        hi = int(math.ceil(pos))
        if lo == hi:
            return xs[lo]
        frac = pos - lo
        return xs[lo] * (1 - frac) + xs[hi] * frac

    return quantile(0.5), quantile(0.25), quantile(0.75)
