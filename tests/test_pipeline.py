import pytest

from bccpp.decomposition import boustrophedon_decompose
from bccpp.generator import random_polygon_with_holes
from bccpp.pipeline import decompose_and_solve


def test_end_to_end_tsp_and_gtsp():
    poly = random_polygon_with_holes(3, n_outer=16, n_holes=2)
    swath = 8.0
    dec, sol_tsp = decompose_and_solve(poly, swath, method="tsp-fixed")
    _, sol_gtsp = decompose_and_solve(poly, swath, method="gtsp-heuristic")
    assert sol_tsp.n_cells == sol_gtsp.n_cells == len(dec.cells)
    assert sol_tsp.coverage > 0.95
    assert sol_gtsp.coverage > 0.95
    # GTSP tối ưu hơn hoặc bằng baseline TSP
    assert sol_gtsp.cycle_cost <= sol_tsp.cycle_cost + 1e-6
    # mỗi tế bào được chọn đúng một phương án, thứ tự là hoán vị
    assert sorted(sol_gtsp.order) == list(range(len(dec.cells)))


def test_gtsp_exact_matches_heuristic_on_small():
    poly = random_polygon_with_holes(3, n_outer=16, n_holes=2)
    dec = boustrophedon_decompose(poly)
    if len(dec.cells) > 9:
        pytest.skip("quá nhiều tế bào cho exact")
    _, h = decompose_and_solve(poly, 8.0, method="gtsp-heuristic")
    _, e = decompose_and_solve(poly, 8.0, method="gtsp-exact")
    assert h.cycle_cost >= e.cycle_cost - 1e-6
    assert (h.cycle_cost - e.cycle_cost) / e.cycle_cost < 0.05
