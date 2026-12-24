"""Boustrophedon cell decomposition cho đa giác có lỗ (sweep-line dọc).

Ý tưởng (Choset 2000):
  * Quét đường thẳng đứng từ trái sang phải qua các hoành độ đỉnh (sự kiện).
  * Giữa hai sự kiện liên tiếp là một "dải" (slab); mặt cắt đa giác theo
    đường thẳng đứng là tập các khoảng ``[y_lo, y_hi]`` rời nhau.
  * Khi qua một sự kiện, liên kết (connectivity) của các khoảng có thể
    tách (split: 1 -> 2), nhập (merge: 2 -> 1) hoặc giữ nguyên (1 <-> 1).
  * Mỗi tế bào (cell) là một chuỗi khoảng kéo dài qua các dải với liên tục
    1-1. Tại điểm tách/nhập, tế bào kết thúc và tế bào mới bắt đầu.
  * Kết quả: mỗi tế bào là một vùng đơn điệu theo trục x (x-monotone), có
    thể phủ bằng đường quét song song đơn giản.
"""
from __future__ import annotations

import time
from dataclasses import dataclass, field
from typing import Dict, List, Optional, Tuple

from .geometry import (
    EPS,
    Edge,
    Point,
    Polygon,
    eval_edge_y,
    signed_area,
    vertical_intervals,
)

# Một dải: (chỉ số slab, y_lo, y_hi, chỉ số cạnh dưới, chỉ số cạnh trên)
SlabRecord = Tuple[int, float, float, int, int]


@dataclass
class Cell:
    index: int
    slab_records: List[SlabRecord]
    polygon: List[Point]
    x_left: float
    x_right: float
    area: float

    @property
    def centroid(self) -> Point:
        return polygon_centroid(self.polygon)


@dataclass
class Decomposition:
    cells: List[Cell]
    events: List[float]
    n_slabs: int
    elapsed_ms: float
    polygon: Polygon
    area: float
    # Thống kê sự kiện (để phân tích)
    n_split: int = 0
    n_merge: int = 0


def polygon_centroid(ring: List[Point]) -> Point:
    """Trọng tâm diện tích của một vòng đơn (công thức shoelace)."""
    n = len(ring)
    area2 = 0.0
    cx = 0.0
    cy = 0.0
    for i in range(n):
        x1, y1 = ring[i]
        x2, y2 = ring[(i + 1) % n]
        cross = x1 * y2 - x2 * y1
        area2 += cross
        cx += (x1 + x2) * cross
        cy += (y1 + y2) * cross
    if abs(area2) < EPS:
        sx = sum(p[0] for p in ring) / n
        sy = sum(p[1] for p in ring) / n
        return (sx, sy)
    return (cx / (3.0 * area2), cy / (3.0 * area2))


def _unique_sorted_x(poly: Polygon) -> List[float]:
    xs = sorted({round(x, 6) for ring in poly.all_rings() for (x, _y) in ring})
    events: List[float] = []
    for x in xs:
        if not events or x - events[-1] > 1e-7:
            events.append(x)
    return events


def _overlap(a_lo: float, a_hi: float, b_lo: float, b_hi: float) -> float:
    return min(a_hi, b_hi) - max(a_lo, b_lo)


def _build_cell_polygon(
    edges: List[Edge], records: List[SlabRecord], events: List[float]
) -> List[Point]:
    """Dựng đa giác biên của tế bào từ các bản ghi dải (chuỗi đơn điệu 1-1)."""
    top: List[Point] = []
    bottom: List[Point] = []
    first = True
    for (slab, _ylo, _yhi, e_lo, e_hi) in records:
        xa = events[slab]
        xb = events[slab + 1]
        yhi_a = eval_edge_y(edges[e_hi], xa)
        yhi_b = eval_edge_y(edges[e_hi], xb)
        ylo_a = eval_edge_y(edges[e_lo], xa)
        ylo_b = eval_edge_y(edges[e_lo], xb)
        if first:
            top.append((xa, yhi_a))
            bottom.append((xa, ylo_a))
            first = False
        top.append((xb, yhi_b))
        bottom.append((xb, ylo_b))

    poly = top + list(reversed(bottom))
    poly = _dedupe_consecutive(poly)
    if len(poly) >= 3 and signed_area(poly) < 0:
        poly.reverse()
    return poly


def _dedupe_consecutive(points: List[Point], eps: float = 1e-7) -> List[Point]:
    out: List[Point] = []
    for p in points:
        if not out or (abs(p[0] - out[-1][0]) > eps or abs(p[1] - out[-1][1]) > eps):
            out.append(p)
    if len(out) > 1 and abs(out[0][0] - out[-1][0]) <= eps and abs(out[0][1] - out[-1][1]) <= eps:
        out.pop()
    return out


def boustrophedon_decompose(poly: Polygon) -> Decomposition:
    """Phân rã boustrophedon đa giác có lỗ bằng sweep-line dọc.

    Độ phức tạp: ``O(n log n)`` để sắp sự kiện và ``O(n log n + n·k)`` cho
    quét (với ``k`` số khoảng trung bình mỗi dải); ở đây dùng quét tuyến tính
    theo số dải nên tổng thể thực tế ~ ``O(n^2)`` worst-case, ``O(n log n)``
    khi số khoảng mỗi dải bị chặn (thường đúng cho đa giác đơn).
    """
    t0 = time.perf_counter()
    edges = poly.all_edges()
    events = _unique_sorted_x(poly)
    n_slabs = max(0, len(events) - 1)

    # Cạnh hoạt động (active edges) cho từng dải: mỗi cạnh chỉ được thêm vào
    # những dải mà khoảng x của nó phủ. Nhờ vậy mỗi dải chỉ quét cạnh liên
    # quan thay vì toàn bộ O(n) cạnh.
    import bisect

    slab_active: List[List[int]] = [[] for _ in range(n_slabs)]
    for idx, ((x1, _y1), (x2, _y2)) in enumerate(edges):
        if abs(x1 - x2) < EPS:
            continue  # cạnh thẳng đứng không cắt đường quét thẳng đứng
        xmin, xmax = (x1, x2) if x1 < x2 else (x2, x1)
        i0 = bisect.bisect_left(events, xmin - 1e-6)
        i1 = bisect.bisect_right(events, xmax + 1e-6) - 1
        for i in range(max(0, i0), min(n_slabs, i1)):
            slab_active[i].append(idx)

    # Mặt cắt tại trung điểm mỗi dải.
    slabs: List[List[Tuple[float, float, int, int]]] = []
    for i in range(n_slabs):
        mid = 0.5 * (events[i] + events[i + 1])
        slabs.append(vertical_intervals(edges, mid, slab_active[i]))

    # Theo dõi tế bào qua các dải với liên tục 1-1.
    cells_records: List[List[SlabRecord]] = []
    prev_active: List[int] = []  # ứng với khoảng của dải trước -> id tế bào
    n_split = 0
    n_merge = 0

    for i in range(n_slabs):
        cur = slabs[i]
        if i == 0:
            cur_active: List[int] = []
            for b, (ylo, yhi, e_lo, e_hi) in enumerate(cur):
                cid = len(cells_records)
                cells_records.append([(i, ylo, yhi, e_lo, e_hi)])
                cur_active.append(cid)
            prev_active = cur_active
            continue

        prev = slabs[i - 1]
        # Ma trận chồng lấn.
        overlap: List[List[bool]] = []
        deg_left = [0] * len(prev)
        deg_right = [0] * len(cur)
        for a, (alo, ahi, _el, _eh) in enumerate(prev):
            row = []
            for b, (blo, bhi, _e2, _e3) in enumerate(cur):
                ov = _overlap(alo, ahi, blo, bhi) > 1e-7
                row.append(ov)
                if ov:
                    deg_left[a] += 1
                    deg_right[b] += 1
            overlap.append(row)

        # Đếm split/merge để phân tích.
        for a in range(len(prev)):
            if deg_left[a] > 1:
                n_split += 1
        for b in range(len(cur)):
            if deg_right[b] > 1:
                n_merge += 1

        cur_active = []
        for b, (blo, bhi, e_lo, e_hi) in enumerate(cur):
            # Tìm khoảng duy nhất bên trái chồng lấn với b.
            neigh = [a for a in range(len(prev)) if overlap[a][b]]
            if (
                len(neigh) == 1
                and deg_left[neigh[0]] == 1
                and deg_right[b] == 1
            ):
                cid = prev_active[neigh[0]]
                cells_records[cid].append((i, blo, bhi, e_lo, e_hi))
                cur_active.append(cid)
            else:
                cid = len(cells_records)
                cells_records.append([(i, blo, bhi, e_lo, e_hi)])
                cur_active.append(cid)
        prev_active = cur_active

    cells: List[Cell] = []
    for cid, records in enumerate(cells_records):
        poly_pts = _build_cell_polygon(edges, records, events)
        x_left = events[records[0][0]]
        x_right = events[records[-1][0] + 1]
        area = abs(signed_area(poly_pts)) if len(poly_pts) >= 3 else 0.0
        cells.append(
            Cell(
                index=cid,
                slab_records=records,
                polygon=poly_pts,
                x_left=x_left,
                x_right=x_right,
                area=area,
            )
        )

    elapsed_ms = (time.perf_counter() - t0) * 1000.0
    from .geometry import polygon_area

    return Decomposition(
        cells=cells,
        events=events,
        n_slabs=n_slabs,
        elapsed_ms=elapsed_ms,
        polygon=poly,
        area=polygon_area(poly),
        n_split=n_split,
        n_merge=n_merge,
    )
