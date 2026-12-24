"""Sinh đa giác ngẫu nhiên có lỗ với seed cố định (benchmark tự tạo).

Đa giác bao ngoài là đa giác "hình sao" (star-shaped) quanh tâm: các đỉnh
được lấy theo góc tăng dần với bán kính bị nhiễu nhẹ -> luôn đơn (simple).
Các lỗ cũng là đa giác sao nhỏ đặt bên trong, không chồng lấn, cách biên
một khoảng an toàn nên luôn nằm trọn trong vùng phủ.
"""
from __future__ import annotations

import math
import random
from typing import Dict, List, Tuple

from .geometry import Polygon, point_in_polygon, polygon_area

Point = Tuple[float, float]


def _star_ring(
    rng: random.Random,
    center: Point,
    n: int,
    radius: float,
    radial_noise: float,
    angle_jitter: float,
) -> List[Point]:
    cx, cy = center
    angles = [2 * math.pi * (i + rng.uniform(-angle_jitter, angle_jitter)) / n for i in range(n)]
    angles.sort()
    ring: List[Point] = []
    for a in angles:
        r = radius * (1.0 + rng.uniform(-radial_noise, radial_noise))
        ring.append((cx + r * math.cos(a), cy + r * math.sin(a)))
    return ring


def _ensure_ccw(ring: List[Point]) -> List[Point]:
    from .geometry import signed_area

    return ring if signed_area(ring) >= 0 else list(reversed(ring))


def _ensure_cw(ring: List[Point]) -> List[Point]:
    from .geometry import signed_area

    return ring if signed_area(ring) <= 0 else list(reversed(ring))


def random_polygon_with_holes(
    seed: int,
    n_outer: int = 24,
    n_holes: int = 0,
    hole_vertices: int = 8,
    outer_radius: float = 100.0,
    radial_noise: float = 0.12,
    angle_jitter: float = 0.25,
) -> Polygon:
    """Sinh một đa giác có lỗ ngẫu nhiên từ ``seed``.

    Tham số
    -------
    n_outer : số đỉnh bao ngoài (điều khiển kích thước bài toán).
    n_holes : số lỗ.
    hole_vertices : số đỉnh mỗi lỗ.
    outer_radius : bán kính danh nghĩa bao ngoài.
    radial_noise : biên độ nhiễu bán kính tương đối (giữ đa giác gần tròn).
    """
    rng = random.Random(seed)
    outer = _ensure_ccw(
        _star_ring(rng, (0.0, 0.0), n_outer, outer_radius, radial_noise, angle_jitter)
    )
    holes: List[List[Point]] = []

    # Bán kính lỗ và vùng đặt tâm lỗ để chắc chắn nằm trong bao ngoài.
    max_hole_r = outer_radius * 0.16
    place_r = outer_radius * 0.45

    attempts = 0
    while len(holes) < n_holes and attempts < 400:
        attempts += 1
        r = rng.uniform(0.35, 1.0) * max_hole_r
        # Tâm lỗ trong đĩa bán kính place_r (tách khỏi tâm một chút).
        ang = rng.uniform(0, 2 * math.pi)
        dist = rng.uniform(0.0, place_r)
        center = (dist * math.cos(ang), dist * math.sin(ang))

        # Không chồng lấn / không quá gần lỗ đã có.
        ok = True
        for h in holes:
            hx = sum(p[0] for p in h) / len(h)
            hy = sum(p[1] for p in h) / len(h)
            hr = max(math.hypot(p[0] - hx, p[1] - hy) for p in h)
            if math.hypot(center[0] - hx, center[1] - hy) < (r + hr) * 1.3:
                ok = False
                break
        if not ok:
            continue

        hole = _star_ring(rng, center, hole_vertices, r, 0.0, 0.2)
        hole = _ensure_cw(hole)
        # Đảm bảo mọi đỉnh lỗ nằm trong bao ngoài (kèm biên an toàn).
        if not all(point_in_polygon(p, Polygon(outer, [])) for p in hole):
            continue
        holes.append(hole)

    return Polygon(outer, holes)


def make_benchmark_set(
    n_instances: int = 30,
    base_seed: int = 1000,
    n_outer_range: Tuple[int, int] = (16, 40),
    n_holes_range: Tuple[int, int] = (1, 3),
    hole_vertices: int = 8,
) -> List[Dict]:
    """Sinh bộ benchmark gồm ``n_instances`` đa giác có lỗ, seed cố định.

    Mỗi phần tử là dict: ``{"id", "seed", "polygon", "n_outer", "n_holes"}``.
    """
    out: List[Dict] = []
    for i in range(n_instances):
        seed = base_seed + i
        rng = random.Random(seed * 7919 + 17)
        n_outer = rng.randint(*n_outer_range)
        n_holes = rng.randint(*n_holes_range)
        poly = random_polygon_with_holes(
            seed, n_outer=n_outer, n_holes=n_holes, hole_vertices=hole_vertices
        )
        out.append(
            {
                "id": i,
                "seed": seed,
                "polygon": poly,
                "n_outer": n_outer,
                "n_holes": len(poly.holes),
                "area": polygon_area(poly),
            }
        )
    return out


def make_scaling_set(
    seeds: List[int] | None = None,
    n_outer_list: List[int] | None = None,
    n_holes: int = 2,
    hole_vertices: int = 8,
) -> List[Dict]:
    """Bộ instance cho thí nghiệm scaling theo số đỉnh ``n`` (cố định số lỗ)."""
    if seeds is None:
        seeds = [0]
    if n_outer_list is None:
        n_outer_list = [8, 12, 16, 24, 32, 48, 64, 96, 128, 192, 256]
    out: List[Dict] = []
    for seed in seeds:
        for n_outer in n_outer_list:
            poly = random_polygon_with_holes(
                seed, n_outer=n_outer, n_holes=n_holes, hole_vertices=hole_vertices
            )
            out.append(
                {
                    "seed": seed,
                    "n_outer": n_outer,
                    "n_holes": len(poly.holes),
                    "polygon": poly,
                    "area": polygon_area(poly),
                }
            )
    return out
