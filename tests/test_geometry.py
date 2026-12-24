import math

import pytest

from bccpp.geometry import (
    Polygon,
    convex_hull,
    min_width_track_angle,
    point_in_polygon,
    polygon_area,
    signed_area,
    vertical_intervals,
)


def square_polygon(side=10.0, cx=0.0, cy=0.0):
    h = side / 2
    outer = [
        (cx - h, cy - h),
        (cx + h, cy - h),
        (cx + h, cy + h),
        (cx - h, cy + h),
    ]
    return Polygon(outer, [])


def square_with_hole():
    outer = [(-10, -10), (10, -10), (10, 10), (-10, 10)]
    hole = [(-2, -2), (-2, 2), (2, 2), (2, -2)]  # CW
    return Polygon(outer, [hole])


def test_signed_area_orientation():
    ccw = [(0, 0), (1, 0), (1, 1), (0, 1)]
    cw = list(reversed(ccw))
    assert signed_area(ccw) == pytest.approx(1.0)
    assert signed_area(cw) == pytest.approx(-1.0)


def test_polygon_area_square():
    assert polygon_area(square_polygon(4.0)) == pytest.approx(16.0)


def test_polygon_area_with_hole():
    p = square_with_hole()
    assert polygon_area(p) == pytest.approx(400.0 - 16.0)


def test_point_in_polygon_with_hole():
    p = square_with_hole()
    assert point_in_polygon((8.0, 8.0), p)
    assert not point_in_polygon((0.0, 0.0), p)      # trong lỗ
    assert not point_in_polygon((20.0, 0.0), p)     # ngoài bao


def test_convex_hull_removes_interior():
    pts = [(0, 0), (2, 0), (2, 2), (0, 2), (1, 1)]
    hull = convex_hull(pts)
    assert len(hull) == 4
    assert (1, 1) not in hull


def test_min_width_track_angle_rectangle():
    # Hình chữ nhật 20 x 4 -> bề rộng nhỏ nhất = 4, hướng cạnh dài (track) = 0
    w, ang = min_width_track_angle([(0, 0), (20, 0), (20, 4), (0, 4)])
    assert w == pytest.approx(4.0)
    # góc chuẩn hoá mod pi ~ 0
    a = ang % math.pi
    assert min(a, math.pi - a) == pytest.approx(0.0, abs=1e-6)


def test_vertical_intervals_square():
    p = square_polygon(10.0)
    iv = vertical_intervals(p.all_edges(), 0.0)
    assert len(iv) == 1
    ylo, yhi, _el, _eh = iv[0]
    assert ylo == pytest.approx(-5.0)
    assert yhi == pytest.approx(5.0)


def test_vertical_intervals_with_hole_gives_two():
    p = square_with_hole()
    iv = vertical_intervals(p.all_edges(), 0.0)  # cắt qua giữa lỗ
    assert len(iv) == 2
