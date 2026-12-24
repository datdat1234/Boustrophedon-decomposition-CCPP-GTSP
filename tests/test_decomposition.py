import math

import pytest

from bccpp.coverage import MODE_FULL, MODE_SINGLE, generate_all_options, make_option
from bccpp.decomposition import boustrophedon_decompose, polygon_centroid
from bccpp.geometry import Polygon, polygon_area
from bccpp.generator import random_polygon_with_holes


def test_decompose_donut_has_split_and_merge():
    # Hình vuông có lỗ ở giữa -> 1 tách (split) và 1 nhập (merge), 4 tế bào.
    outer = [(-10, -10), (10, -10), (10, 10), (-10, 10)]
    hole = [(-2, -2), (-2, 2), (2, 2), (2, -2)]
    poly = Polygon(outer, [hole])
    dec = boustrophedon_decompose(poly)
    assert dec.n_split >= 1
    assert dec.n_merge >= 1
    total = sum(c.area for c in dec.cells)
    assert total == pytest.approx(polygon_area(poly), rel=1e-9)


@pytest.mark.parametrize("seed,n,h", [(1, 16, 2), (2, 24, 3), (3, 32, 1), (5, 48, 3)])
def test_area_conservation_random(seed, n, h):
    poly = random_polygon_with_holes(seed, n_outer=n, n_holes=h)
    dec = boustrophedon_decompose(poly)
    total = sum(c.area for c in dec.cells)
    assert total == pytest.approx(polygon_area(poly), rel=1e-7)
    assert len(dec.cells) >= 1


def test_cells_are_x_monotone_single_interval():
    # Mỗi tế bào có bề rộng dương và đa giác hợp lệ (>= 3 đỉnh)
    poly = random_polygon_with_holes(2, n_outer=20, n_holes=2)
    dec = boustrophedon_decompose(poly)
    for c in dec.cells:
        assert len(c.polygon) >= 3
        assert c.x_right > c.x_left
        assert c.area > 0


def test_no_holes_single_cell():
    # Đa giác gần tròn (không lỗ) -> chỉ 1 tế bào
    poly = random_polygon_with_holes(0, n_outer=12, n_holes=0)
    dec = boustrophedon_decompose(poly)
    assert len(dec.cells) == 1


def test_centroid_inside_convex_square():
    c = polygon_centroid([(0, 0), (4, 0), (4, 4), (0, 4)])
    assert c[0] == pytest.approx(2.0)
    assert c[1] == pytest.approx(2.0)
