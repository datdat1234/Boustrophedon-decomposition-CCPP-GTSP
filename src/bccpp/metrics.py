"""Đo các metric chuẩn của CCPP bằng rasterize lưới.

Metric:
  * coverage (%) : tỉ lệ diện tích vùng phủ nằm trong bán kính swath/2 của
                   đường đi.
  * overlap (%)  : tỉ lệ diện tích được phủ >= 2 lần trên diện tích được phủ.
  * path_length  : tổng độ dài polyline.
  * turns        : số lần quay (đã đếm trong coverage + chuyển tế bào).

Rasterize dùng numpy, tự cài đặt point-in-polygon vector hoá.
"""
from __future__ import annotations

import math
from typing import List, Sequence, Tuple

import numpy as np

from .geometry import Point, Polygon


def _points_in_ring_vec(px: np.ndarray, py: np.ndarray, ring: Sequence[Point]) -> np.ndarray:
    inside = np.zeros(px.shape, dtype=bool)
    n = len(ring)
    for i in range(n):
        x1, y1 = ring[i]
        x2, y2 = ring[(i + 1) % n]
        cond = (y1 > py) != (y2 > py)
        if not cond.any():
            continue
        denom = (y2 - y1)
        # tránh chia 0
        safe = np.where(np.abs(denom) < 1e-12, 1e-12, denom)
        xin = x1 + (py - y1) * (x2 - x1) / safe
        inside ^= cond & (px < xin)
    return inside


def points_in_polygon_vec(px: np.ndarray, py: np.ndarray, poly: Polygon) -> np.ndarray:
    inside = _points_in_ring_vec(px, py, poly.outer)
    for hole in poly.holes:
        inside &= ~_points_in_ring_vec(px, py, hole)
    return inside


def polyline_length(points: Sequence[Point]) -> float:
    L = 0.0
    for i in range(len(points) - 1):
        L += math.hypot(points[i + 1][0] - points[i][0], points[i + 1][1] - points[i][1])
    return L


def rasterize_coverage(
    poly: Polygon,
    polyline: Sequence[Point],
    swath: float,
    max_cells: int = 300_000,
    step: float | None = None,
) -> Tuple[float, float]:
    """Tính ``(coverage, overlap)`` theo tỉ lệ [0, 1].

    * ``coverage`` = số ô mục tiêu được phủ / tổng số ô mục tiêu.
    * ``overlap``  = số ô được phủ >= 2 lần / số ô được phủ >= 1 lần.

    Đường đi được xem là phủ mọi điểm cách nó <= ``swath / 2``.
    """
    if not polyline:
        return 0.0, 0.0
    xs_ring = [p[0] for p in poly.outer]
    ys_ring = [p[1] for p in poly.outer]
    xmin, xmax = min(xs_ring), max(xs_ring)
    ymin, ymax = min(ys_ring), max(ys_ring)

    g = step if step is not None else swath / 3.0
    # Giới hạn số ô để giữ thời gian chấp nhận được.
    while ((xmax - xmin) / g + 1) * ((ymax - ymin) / g + 1) > max_cells:
        g *= 1.3

    xs = np.arange(xmin + g / 2, xmax, g)
    ys = np.arange(ymin + g / 2, ymax, g)
    if xs.size == 0 or ys.size == 0:
        return 0.0, 0.0
    GX, GY = np.meshgrid(xs, ys)
    px = GX.ravel()
    py = GY.ravel()

    target = points_in_polygon_vec(px, py, poly)
    n_target = int(target.sum())
    if n_target == 0:
        return 0.0, 0.0

    count = np.zeros(GY.shape, dtype=np.int32)
    radius = swath / 2.0
    r2 = radius * radius

    # Với mỗi đoạn của polyline, cập nhật các ô trong hộp bao mở rộng.
    for i in range(len(polyline) - 1):
        ax, ay = polyline[i]
        bx, by = polyline[i + 1]
        if ax == bx and ay == by:
            continue
        ix0 = int((min(ax, bx) - radius - xmin) / g)
        ix1 = int((max(ax, bx) + radius - xmin) / g) + 1
        iy0 = int((min(ay, by) - radius - ymin) / g)
        iy1 = int((max(ay, by) + radius - ymin) / g) + 1
        ix0 = max(0, ix0)
        iy0 = max(0, iy0)
        ix1 = min(xs.size, ix1)
        iy1 = min(ys.size, iy1)
        if ix1 <= ix0 or iy1 <= iy0:
            continue
        sub_x = xs[ix0:ix1]
        sub_y = ys[iy0:iy1]
        SX, SY = np.meshgrid(sub_x, sub_y)
        dx, dy = bx - ax, by - ay
        L2 = dx * dx + dy * dy
        t = ((SX - ax) * dx + (SY - ay) * dy) / L2
        t = np.clip(t, 0.0, 1.0)
        projx = ax + t * dx
        projy = ay + t * dy
        d2 = (SX - projx) ** 2 + (SY - projy) ** 2
        hit = d2 <= r2
        count_view = count[iy0:iy1, ix0:ix1]
        count_view[hit] += 1

    target2d = target.reshape(GY.shape)
    covered = target2d & (count >= 1)
    covered_twice = target2d & (count >= 2)
    n_cov = int(covered.sum())
    if n_cov == 0:
        return 0.0, 0.0
    coverage = n_cov / n_target
    overlap = int(covered_twice.sum()) / n_cov
    return coverage, overlap
