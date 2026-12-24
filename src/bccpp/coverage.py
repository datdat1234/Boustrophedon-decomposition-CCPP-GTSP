"""Sinh đường phủ kiểu boustrophedon (lawnmower) cho từng tế bào.

Mỗi tế bào có thể được quét theo nhiều *hướng quét* (track angle) và hai
*chiều* (xuôi / ngược). Mỗi lựa chọn cho ta một phương án có:
    entry  - điểm vào tế bào
    exit   - điểm ra tế bào
    length - tổng độ dài đường đi bên trong tế bào (kể cả đoạn nối)
    turns  - số lần quay bên trong tế bào
    path   - polyline (toạ độ gốc)

Các phương án này chính là các "nút" trong mô hình GTSP (mỗi tế bào là một
cluster). Việc chọn (hướng quét, chiều) và thứ tự tế bào được tối ưu đồng
thời bởi bộ giải GTSP.
"""
from __future__ import annotations

import math
from dataclasses import dataclass, field
from typing import Iterable, List, Optional, Sequence, Tuple

from .decomposition import Cell, Decomposition
from .geometry import (
    EPS,
    Edge,
    Point,
    min_width_track_angle,
    rotate_points,
    vertical_intervals,
)

# Chế độ tập hướng quét ứng viên cho mỗi tế bào.
MODE_SINGLE = "single"        # một hướng cố định toàn cục (baseline)
MODE_ORTHOGONAL = "orthogonal"  # {0, 90}
MODE_CALIPER = "caliper"      # {theta*, theta*+90} từ rotating calipers
MODE_FULL = "full"            # hợp của cả 0, 90, theta*, theta*+90


@dataclass
class SweepOption:
    cell: int
    track_angle: float      # hướng đường quét (radian), trong [0, pi)
    direction: int          # +1 xuôi, -1 ngược
    entry: Point
    exit: Point
    length: float
    turns: int
    n_tracks: int
    path: List[Point] = field(repr=False)

    def reversed_copy(self) -> "SweepOption":
        return SweepOption(
            cell=self.cell,
            track_angle=self.track_angle,
            direction=-self.direction,
            entry=self.exit,
            exit=self.entry,
            length=self.length,
            turns=self.turns,
            n_tracks=self.n_tracks,
            path=list(reversed(self.path)),
        )


def _ring_edges(ring: Sequence[Point]) -> List[Edge]:
    n = len(ring)
    return [(ring[i], ring[(i + 1) % n]) for i in range(n)]


def _horizontal_intervals(ring: Sequence[Point], y: float) -> List[Tuple[float, float]]:
    """Các khoảng x nằm trong vòng khi cắt bởi đường ngang ``Y = y``.

    Cài bằng cách đổi vai trò x<->y rồi gọi ``vertical_intervals`` (even-odd).
    """
    edges = _ring_edges(ring)
    swapped = [((e[0][1], e[0][0]), (e[1][1], e[1][0])) for e in edges]
    iv = vertical_intervals(swapped, y)
    return [(lo, hi) for (lo, hi, _a, _b) in iv]


def _polyline_length(points: Sequence[Point]) -> float:
    L = 0.0
    for i in range(len(points) - 1):
        L += math.hypot(points[i + 1][0] - points[i][0], points[i + 1][1] - points[i][1])
    return L


def _track_positions(lo: float, hi: float, swath: float) -> List[float]:
    """Vị trí các đường quét (cách đều, phủ kín, hai biên cách nửa swath)."""
    extent = hi - lo
    if extent <= EPS:
        return [0.5 * (lo + hi)]
    if extent <= swath:
        return [0.5 * (lo + hi)]
    k = int(math.ceil(extent / swath))
    if k <= 1:
        return [0.5 * (lo + hi)]
    first = lo + 0.5 * swath
    last = hi - 0.5 * swath
    step = (last - first) / (k - 1)
    return [first + i * step for i in range(k)]


def lawnmower_single_direction(
    cell_poly: Sequence[Point], track_angle: float, swath: float
) -> Optional[Tuple[List[Point], int, int]]:
    """Sinh polyline lawnmower theo một hướng quét (chiều xuôi).

    Trả về ``(path, n_tracks, n_segments)`` hoặc ``None`` nếu suy biến.
    """
    # Quay để đường quét thành phương ngang (trục x').
    rot = rotate_points(cell_poly, -track_angle)
    ys = [p[1] for p in rot]
    y_lo, y_hi = min(ys), max(ys)
    positions = _track_positions(y_lo, y_hi, swath)

    path_rot: List[Point] = []
    n_tracks = 0
    n_segments = 0
    for k, yk in enumerate(positions):
        intervals = _horizontal_intervals(rot, yk)
        if not intervals:
            continue
        n_tracks += 1
        # Chiều quét xen kẽ để thành boustrophedon.
        forward = (k % 2 == 0)
        if not forward:
            intervals = list(reversed(intervals))
        for (xlo, xhi) in intervals:
            if forward:
                path_rot.append((xlo, yk))
                path_rot.append((xhi, yk))
            else:
                path_rot.append((xhi, yk))
                path_rot.append((xlo, yk))
            n_segments += 1

    if len(path_rot) < 2 or n_segments == 0:
        return None

    # Quay lại toạ độ gốc.
    path = rotate_points(path_rot, track_angle)
    return path, n_tracks, n_segments


def make_option(
    cell_index: int,
    cell_poly: Sequence[Point],
    track_angle: float,
    swath: float,
    direction: int = 1,
) -> Optional[SweepOption]:
    res = lawnmower_single_direction(cell_poly, track_angle, swath)
    if res is None:
        return None
    path, n_tracks, n_segments = res
    opt = SweepOption(
        cell=cell_index,
        track_angle=track_angle % math.pi,
        direction=1,
        entry=path[0],
        exit=path[-1],
        length=_polyline_length(path),
        turns=max(0, n_segments - 1),
        n_tracks=n_tracks,
        path=path,
    )
    if direction == -1:
        opt = opt.reversed_copy()
    return opt


def candidate_angles(
    cell: Cell,
    mode: str = MODE_FULL,
    global_angle: float = 0.0,
) -> List[float]:
    """Tập hướng quét ứng viên (mod pi, đã khử trùng)."""
    def norm(a: float) -> float:
        a = a % math.pi
        return a

    raw: List[float]
    if mode == MODE_SINGLE:
        raw = [global_angle]
    elif mode == MODE_ORTHOGONAL:
        raw = [0.0, math.pi / 2]
    elif mode == MODE_CALIPER:
        _w, theta = min_width_track_angle(cell.polygon)
        raw = [theta, theta + math.pi / 2]
    elif mode == MODE_FULL:
        _w, theta = min_width_track_angle(cell.polygon)
        raw = [0.0, math.pi / 2, theta, theta + math.pi / 2]
    else:
        raise ValueError(f"mode không hợp lệ: {mode}")

    out: List[float] = []
    for a in raw:
        a = norm(a)
        if all(abs(a - b) > 1e-3 for b in out):
            out.append(a)
    return out


def generate_options(
    cell: Cell,
    swath: float,
    mode: str = MODE_FULL,
    global_angle: float = 0.0,
    both_directions: bool = True,
) -> List[SweepOption]:
    """Sinh danh sách phương án (hướng quét × chiều) cho một tế bào."""
    angles = candidate_angles(cell, mode=mode, global_angle=global_angle)
    opts: List[SweepOption] = []
    seen: List[Tuple[float, float, float, float]] = []

    def _sig(o: SweepOption) -> Tuple[float, float, float, float]:
        return (
            round(o.entry[0], 4),
            round(o.entry[1], 4),
            round(o.exit[0], 4),
            round(o.exit[1], 4),
        )

    for a in angles:
        for d in ((1, -1) if both_directions else (1,)):
            o = make_option(cell.index, cell.polygon, a, swath, direction=d)
            if o is None:
                continue
            s = _sig(o)
            if s in seen:
                continue
            seen.append(s)
            opts.append(o)
    if not opts:
        # Tế bào quá nhỏ: tạo một phương án điểm duy nhất tại trọng tâm.
        c = cell.centroid
        opts.append(
            SweepOption(
                cell=cell.index,
                track_angle=0.0,
                direction=1,
                entry=c,
                exit=c,
                length=0.0,
                turns=0,
                n_tracks=0,
                path=[c, c],
            )
        )
    return opts


def generate_all_options(
    decomp: Decomposition,
    swath: float,
    mode: str = MODE_FULL,
    global_angle: float = 0.0,
    both_directions: bool = True,
) -> List[List[SweepOption]]:
    """Sinh phương án cho toàn bộ tế bào: trả về list theo tế bào."""
    return [
        generate_options(cell, swath, mode=mode, global_angle=global_angle,
                         both_directions=both_directions)
        for cell in decomp.cells
    ]
