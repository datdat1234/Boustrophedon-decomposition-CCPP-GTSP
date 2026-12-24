import math

import pytest

from bccpp.coverage import (
    MODE_CALIPER,
    MODE_FULL,
    MODE_SINGLE,
    generate_options,
    make_option,
)
from bccpp.decomposition import boustrophedon_decompose
from bccpp.geometry import Polygon
from bccpp.metrics import polyline_length, rasterize_coverage


def rect_polygon(w=10.0, h=4.0):
    return Polygon([(0, 0), (w, 0), (w, h), (0, h)], [])


def test_lawnmower_option_entry_exit_and_length():
    poly = rect_polygon(10, 4)
    dec = boustrophedon_decompose(poly)
    cell = dec.cells[0]
    opt = make_option(cell.index, cell.polygon, 0.0, swath=1.0, direction=1)
    assert opt is not None
    assert opt.path[0] == opt.entry
    assert opt.path[-1] == opt.exit
    assert opt.length == pytest.approx(polyline_length(opt.path))
    assert opt.n_tracks >= 4  # chiều rộng 4, swath 1


def test_reverse_option_swaps_entry_exit():
    poly = rect_polygon(10, 4)
    cell = boustrophedon_decompose(poly).cells[0]
    o1 = make_option(cell.index, cell.polygon, 0.0, 1.0, direction=1)
    o2 = make_option(cell.index, cell.polygon, 0.0, 1.0, direction=-1)
    assert o1.entry == o2.exit
    assert o1.exit == o2.entry
    assert o1.length == pytest.approx(o2.length)


def test_candidate_modes():
    poly = rect_polygon(20, 4)
    cell = boustrophedon_decompose(poly).cells[0]
    assert len(generate_options(cell, 1.0, mode=MODE_SINGLE, global_angle=0.0, both_directions=False)) == 1
    full = generate_options(cell, 1.0, mode=MODE_FULL)
    assert len(full) >= 2
    # caliper: {theta*, theta*+90}; hướng tối ưu song song cạnh dài (0 rad)
    cal = generate_options(cell, 1.0, mode=MODE_CALIPER, both_directions=False)
    assert len(cal) == 2
    best = min(cal, key=lambda o: o.n_tracks)
    ang = best.track_angle % math.pi
    assert min(ang, math.pi - ang) == pytest.approx(0.0, abs=1e-3)
    assert best.n_tracks == 4  # ít đường quét nhất = bề rộng 4 / swath 1


def test_rectangle_full_coverage_high():
    # Phủ hình chữ nhật 20x6 với swath 1 -> coverage phải ~ 100%
    poly = rect_polygon(20, 6)
    dec = boustrophedon_decompose(poly)
    cell = dec.cells[0]
    opt = make_option(cell.index, cell.polygon, 0.0, 1.0, direction=1)
    cov, ov = rasterize_coverage(poly, opt.path, swath=1.0)
    assert cov > 0.97
    assert 0.0 <= ov <= 1.0


def test_rasterize_empty_path_zero():
    poly = rect_polygon(10, 10)
    cov, ov = rasterize_coverage(poly, [], swath=1.0)
    assert cov == 0.0 and ov == 0.0
