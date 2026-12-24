"""Boustrophedon decomposition & Complete Coverage Path Planning as GTSP.

Chủ đề 5 - Advanced Algorithms.
Toàn bộ lõi thuật toán (phân rã ô, sinh đường phủ, GTSP/ATSP) được tự cài đặt.
"""
from .geometry import (
    Polygon,
    signed_area,
    polygon_area,
    point_in_ring,
    point_in_polygon,
    convex_hull,
    min_width_track_angle,
    vertical_intervals,
)
from .generator import random_polygon_with_holes, make_benchmark_set

__all__ = [
    "Polygon",
    "signed_area",
    "polygon_area",
    "point_in_ring",
    "point_in_polygon",
    "convex_hull",
    "min_width_track_angle",
    "vertical_intervals",
    "random_polygon_with_holes",
    "make_benchmark_set",
]
