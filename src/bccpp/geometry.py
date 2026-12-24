"""Hình học phẳng lõi - tự cài đặt, không dùng thư viện hình học ngoài.

Quy ước:
  * Một ``Polygon`` gồm đường bao ngoài (CCW) và danh sách lỗ (CW).
  * Điểm là tuple ``(x, y)`` kiểu float.
  * Mọi phép tính dùng số thực dấu phẩy động, có epsilon để chống suy biến.
"""
from __future__ import annotations

import math
from dataclasses import dataclass, field
from typing import List, Sequence, Tuple

EPS = 1e-9
Point = Tuple[float, float]
Edge = Tuple[Point, Point]


@dataclass
class Polygon:
    """Đa giác có lỗ: ``outer`` CCW, mỗi ``hole`` là một vòng khép kín."""

    outer: List[Point]
    holes: List[List[Point]] = field(default_factory=list)

    def all_rings(self) -> List[List[Point]]:
        return [self.outer] + list(self.holes)

    def all_edges(self) -> List[Edge]:
        edges: List[Edge] = []
        for ring in self.all_rings():
            n = len(ring)
            for i in range(n):
                edges.append((ring[i], ring[(i + 1) % n]))
        return edges


# ---------------------------------------------------------------------------
# Diện tích & điểm trong đa giác
# ---------------------------------------------------------------------------
def signed_area(ring: Sequence[Point]) -> float:
    """Diện tích có dấu (dương nếu CCW)."""
    s = 0.0
    n = len(ring)
    for i in range(n):
        x1, y1 = ring[i]
        x2, y2 = ring[(i + 1) % n]
        s += x1 * y2 - x2 * y1
    return 0.5 * s


def polygon_area(poly: Polygon) -> float:
    """Diện tích vùng phủ = diện tích bao ngoài trừ diện tích các lỗ."""
    a = abs(signed_area(poly.outer))
    for hole in poly.holes:
        a -= abs(signed_area(hole))
    return a


def point_in_ring(pt: Point, ring: Sequence[Point]) -> bool:
    """Kiểm tra điểm trong vòng (ray casting, quy tắc even-odd nửa mở)."""
    x, y = pt
    inside = False
    n = len(ring)
    for i in range(n):
        x1, y1 = ring[i]
        x2, y2 = ring[(i + 1) % n]
        if (y1 > y) != (y2 > y):
            xin = x1 + (y - y1) * (x2 - x1) / (y2 - y1)
            if x < xin:
                inside = not inside
    return inside


def point_in_polygon(pt: Point, poly: Polygon) -> bool:
    """Điểm thuộc vùng phủ: trong bao ngoài và không nằm trong lỗ nào."""
    if not point_in_ring(pt, poly.outer):
        return False
    for hole in poly.holes:
        if point_in_ring(pt, hole):
            return False
    return True


# ---------------------------------------------------------------------------
# Bao lồi (monotone chain) & rotating calipers
# ---------------------------------------------------------------------------
def convex_hull(points: Sequence[Point]) -> List[Point]:
    """Bao lồi CCW bằng thuật toán monotone chain, O(n log n)."""
    pts = sorted(set((float(x), float(y)) for x, y in points))
    if len(pts) <= 1:
        return pts

    def cross(o: Point, a: Point, b: Point) -> float:
        return (a[0] - o[0]) * (b[1] - o[1]) - (a[1] - o[1]) * (b[0] - o[0])

    lower: List[Point] = []
    for p in pts:
        while len(lower) >= 2 and cross(lower[-2], lower[-1], p) <= 0:
            lower.pop()
        lower.append(p)
    upper: List[Point] = []
    for p in reversed(pts):
        while len(upper) >= 2 and cross(upper[-2], upper[-1], p) <= 0:
            upper.pop()
        upper.append(p)
    return lower[:-1] + upper[:-1]


def _dist_point_line(p: Point, a: Point, b: Point) -> float:
    ex, ey = b[0] - a[0], b[1] - a[1]
    L = math.hypot(ex, ey)
    if L < EPS:
        return math.hypot(p[0] - a[0], p[1] - a[1])
    return abs(ex * (a[1] - p[1]) - (a[0] - p[0]) * ey) / L


def min_width_track_angle(points: Sequence[Point]) -> Tuple[float, float]:
    """Rotating calipers: tìm bề rộng nhỏ nhất của bao lồi.

    Trả về ``(min_width, track_angle)`` trong đó ``track_angle`` (radian) là
    hướng *dọc theo cạnh* ứng với bề rộng nhỏ nhất. Đây là hướng của các
    đường quét (track) giúp số lần quay ít nhất, vì khi đó số đường quét
    ``= bề_rộng / swath`` là nhỏ nhất (đường quét chạy dọc theo chiều dài).

    Cài đặt O(h^2) trên bao lồi ``h`` đỉnh (đủ nhanh cho tế bào, và tương
    đương O(h) nếu dùng hai con trỏ kiểu calipers; ``h`` rất nhỏ với tế bào).
    """
    hull = convex_hull(points)
    h = len(hull)
    if h < 3:
        # Suy biến: đoạn thẳng -> hướng dọc theo đoạn.
        if h == 2:
            ang = math.atan2(hull[1][1] - hull[0][1], hull[1][0] - hull[0][0])
            return 0.0, ang
        return 0.0, 0.0

    best_w = float("inf")
    best_ang = 0.0
    for i in range(h):
        a = hull[i]
        b = hull[(i + 1) % h]
        # Bề rộng theo pháp tuyến của cạnh ab = khoảng cách lớn nhất tới cạnh.
        w = 0.0
        for p in hull:
            d = _dist_point_line(p, a, b)
            if d > w:
                w = d
        if w < best_w - EPS:
            best_w = w
            best_ang = math.atan2(b[1] - a[1], b[0] - a[0])
    return best_w, best_ang


# ---------------------------------------------------------------------------
# Giao đường quét thẳng đứng với đa giác -> các khoảng bên trong
# ---------------------------------------------------------------------------
def vertical_intervals(
    edges: Sequence[Edge],
    x: float,
    indices: Sequence[int] | None = None,
) -> List[Tuple[float, float, int, int]]:
    """Cắt đa giác bởi đường thẳng đứng ``X = x``.

    Trả về danh sách ``(y_lo, y_hi, edge_lo, edge_hi)`` đã sắp theo ``y_lo``,
    trong đó ``edge_lo`` / ``edge_hi`` là chỉ số cạnh (trong ``edges``) tạo ra
    biên dưới / biên trên của khoảng. Dùng quy tắc even-odd nửa mở
    ``(x1 <= x < x2) or (x2 <= x < x1)`` để tránh đếm đôi tại đỉnh.

    ``indices`` cho phép chỉ quét một tập cạnh đang hoạt động (active edges)
    của sweep-line, thay vì toàn bộ cạnh -> hạ chi phí từ O(n) mỗi dải xuống
    O(số cạnh hoạt động).
    """
    hits: List[Tuple[float, int]] = []
    idx_iter = range(len(edges)) if indices is None else indices
    for idx in idx_iter:
        (x1, y1), (x2, y2) = edges[idx]
        if (x1 <= x < x2) or (x2 <= x < x1):
            t = (x - x1) / (x2 - x1)
            y = y1 + t * (y2 - y1)
            hits.append((y, idx))
    hits.sort(key=lambda h: h[0])
    intervals: List[Tuple[float, float, int, int]] = []
    for k in range(0, len(hits) - 1, 2):
        y_lo, e_lo = hits[k]
        y_hi, e_hi = hits[k + 1]
        if y_hi - y_lo > EPS:
            intervals.append((y_lo, y_hi, e_lo, e_hi))
    return intervals


def eval_edge_y(edge: Edge, x: float) -> float:
    """Tung độ giao điểm của cạnh với đường thẳng đứng ``X = x``."""
    (x1, y1), (x2, y2) = edge
    if abs(x2 - x1) < EPS:
        return 0.5 * (y1 + y2)
    t = (x - x1) / (x2 - x1)
    return y1 + t * (y2 - y1)


def rotate_points(points: Sequence[Point], angle: float) -> List[Point]:
    """Quay tập điểm quanh gốc tọa độ một góc ``angle`` (radian)."""
    c, s = math.cos(angle), math.sin(angle)
    return [(x * c - y * s, x * s + y * c) for x, y in points]
