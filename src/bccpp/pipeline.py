"""Ghép pipeline: phân rã -> sinh phương án -> sắp thứ tự (TSP/GTSP) -> đo metric."""
from __future__ import annotations

import math
import time
from dataclasses import dataclass, field
from typing import List, Optional, Sequence, Tuple

from .coverage import (
    MODE_FULL,
    MODE_SINGLE,
    SweepOption,
    generate_all_options,
    generate_options,
    make_option,
)
from .decomposition import Decomposition, boustrophedon_decompose
from .geometry import Point, Polygon
from .gtsp import (
    GTSPInstance,
    GTSPNode,
    aco_gtsp,
    gtsp_exact,
    gtsp_heuristic,
    lns_gtsp,
    reopt_options,
)
from .metrics import rasterize_coverage
from .tsp import solve_tsp


@dataclass
class Solution:
    method: str
    order: List[int]
    options: List[SweepOption]
    cycle_cost: float
    turns: int
    n_cells: int
    path_points: List[Point]
    t_decomp_ms: float
    t_option_ms: float
    t_solve_ms: float
    coverage: float = float("nan")
    overlap: float = float("nan")
    t_metrics_ms: float = 0.0
    extra: dict = field(default_factory=dict)


def _cycle_cost(options: Sequence[SweepOption]) -> float:
    m = len(options)
    if m == 0:
        return 0.0
    c = 0.0
    for i in range(m):
        a = options[i]
        b = options[(i + 1) % m]
        c += a.length
        c += math.hypot(a.exit[0] - b.entry[0], a.exit[1] - b.entry[1])
    return c


def build_instance(options_by_cell: Sequence[Sequence[SweepOption]]) -> GTSPInstance:
    clusters: List[List[GTSPNode]] = []
    for cell_opts in options_by_cell:
        nodes = [
            GTSPNode(
                cell=o.cell,
                entry=o.entry,
                exit=o.exit,
                length=o.length,
                payload=o,
            )
            for o in cell_opts
        ]
        clusters.append(nodes)
    return GTSPInstance(clusters)


def _assemble(
    options: Sequence[SweepOption],
    method: str,
    t_decomp_ms: float,
    t_option_ms: float,
    t_solve_ms: float,
) -> Solution:
    m = len(options)
    path_points: List[Point] = []
    if m > 0:
        path_points = list(options[0].path)
        for k in range(1, m):
            path_points.extend(options[k].path)
        # đóng vòng: nối điểm cuối về điểm đầu
        path_points.append(options[0].entry)
    turns = sum(o.turns for o in options) + (m if m >= 2 else 0)
    return Solution(
        method=method,
        order=[o.cell for o in options],
        options=list(options),
        cycle_cost=_cycle_cost(options),
        turns=turns,
        n_cells=m,
        path_points=path_points,
        t_decomp_ms=t_decomp_ms,
        t_option_ms=t_option_ms,
        t_solve_ms=t_solve_ms,
    )


def compute_metrics(sol: Solution, poly: Polygon, swath: float) -> Solution:
    t0 = time.perf_counter()
    cov, ov = rasterize_coverage(poly, sol.path_points, swath)
    sol.coverage = cov
    sol.overlap = ov
    sol.t_metrics_ms = (time.perf_counter() - t0) * 1000.0
    return sol


# ---------------------------------------------------------------------------
# Baseline: sắp thứ tự tế bào bằng TSP (NN + 2-opt)
# ---------------------------------------------------------------------------
def tsp_baseline(
    decomp: Decomposition,
    swath: float,
    global_angle: float = math.pi / 2,
    reopt: bool = False,
    option_mode: str = MODE_FULL,
) -> Solution:
    """Baseline TSP: sắp thứ tự tế bào theo trọng tâm, quét cố định một hướng.

    ``reopt=True``: giữ thứ tự TSP nhưng cho phép chọn lại (hướng quét, chiều)
    tối ưu bằng DP - dùng để tách ảnh hưởng của "thứ tự" và "hướng quét".
    """
    t_opt0 = time.perf_counter()
    m = len(decomp.cells)
    if reopt:
        options_by_cell = generate_all_options(decomp, swath, mode=option_mode)
    else:
        options_by_cell = []
        for cell in decomp.cells:
            o = make_option(cell.index, cell.polygon, global_angle, swath, direction=1)
            if o is None:
                o = generate_options(cell, swath, mode=MODE_SINGLE, global_angle=global_angle)[0]
            options_by_cell.append([o])
    t_option_ms = (time.perf_counter() - t_opt0) * 1000.0

    # Ma trận khoảng cách trọng tâm (đối xứng) cho TSP.
    cents = [cell.centroid for cell in decomp.cells]
    dist = [
        [math.hypot(cents[i][0] - cents[j][0], cents[i][1] - cents[j][1]) for j in range(m)]
        for i in range(m)
    ]
    t_solve0 = time.perf_counter()
    _cost, order = solve_tsp(dist, try_all_starts=True, use_two_opt=True)
    if reopt:
        inst = build_instance(options_by_cell)
        _c, node_seq = reopt_options(inst, order)
        chosen = [inst.nodes[v].payload for v in node_seq]
    else:
        chosen = [options_by_cell[c][0] for c in order]
    t_solve_ms = (time.perf_counter() - t_solve0) * 1000.0
    return _assemble(
        chosen,
        method="tsp-reopt" if reopt else "tsp-fixed",
        t_decomp_ms=decomp.elapsed_ms,
        t_option_ms=t_option_ms,
        t_solve_ms=t_solve_ms,
    )


# ---------------------------------------------------------------------------
# GTSP
# ---------------------------------------------------------------------------
def gtsp_solve(
    decomp: Decomposition,
    swath: float,
    mode: str = MODE_FULL,
    solver: str = "heuristic",
    seed: int = 0,
    lns_time: float = 2.0,
    aco_iter: int = 40,
    starts: str = "multi",
    max_rounds: int = 60,
) -> Solution:
    t_opt0 = time.perf_counter()
    options_by_cell = generate_all_options(decomp, swath, mode=mode)
    t_option_ms = (time.perf_counter() - t_opt0) * 1000.0

    t_solve0 = time.perf_counter()
    inst = build_instance(options_by_cell)
    if solver == "heuristic":
        _cost, node_seq = gtsp_heuristic(inst, max_rounds=max_rounds, starts=starts)
    elif solver == "exact":
        _cost, node_seq = gtsp_exact(inst)
    elif solver == "lns":
        init = gtsp_heuristic(inst, max_rounds=max_rounds, starts=starts)[1]
        _cost, node_seq = lns_gtsp(inst, seed=seed, time_limit=lns_time, init_seq=init)
    elif solver == "aco":
        init = gtsp_heuristic(inst, max_rounds=max_rounds, starts=starts)[1]
        _cost, node_seq = aco_gtsp(inst, seed=seed, n_iter=aco_iter, init_seq=init)
    else:
        raise ValueError(f"solver không hợp lệ: {solver}")
    chosen = [inst.nodes[v].payload for v in node_seq]
    t_solve_ms = (time.perf_counter() - t_solve0) * 1000.0
    return _assemble(
        chosen,
        method=f"gtsp-{solver}",
        t_decomp_ms=decomp.elapsed_ms,
        t_option_ms=t_option_ms,
        t_solve_ms=t_solve_ms,
    )


def decompose_and_solve(
    poly: Polygon,
    swath: float,
    method: str = "gtsp-heuristic",
    mode: str = MODE_FULL,
    seed: int = 0,
    lns_time: float = 2.0,
    compute_metric: bool = True,
    starts: str = "multi",
    max_rounds: int = 60,
) -> Tuple[Decomposition, Solution]:
    """Tiện ích: phân rã rồi giải bằng phương pháp chỉ định."""
    decomp = boustrophedon_decompose(poly)
    if method == "tsp-fixed":
        sol = tsp_baseline(decomp, swath, reopt=False)
    elif method == "tsp-reopt":
        sol = tsp_baseline(decomp, swath, reopt=True, option_mode=mode)
    elif method == "gtsp-exact":
        sol = gtsp_solve(decomp, swath, mode=mode, solver="exact")
    elif method == "gtsp-heuristic":
        sol = gtsp_solve(decomp, swath, mode=mode, solver="heuristic",
                         starts=starts, max_rounds=max_rounds)
    elif method == "gtsp-lns":
        sol = gtsp_solve(decomp, swath, mode=mode, solver="lns", seed=seed,
                         lns_time=lns_time, starts=starts, max_rounds=max_rounds)
    elif method == "gtsp-aco":
        sol = gtsp_solve(decomp, swath, mode=mode, solver="aco", seed=seed,
                         starts=starts, max_rounds=max_rounds)
    else:
        raise ValueError(method)
    if compute_metric:
        compute_metrics(sol, poly, swath)
    return decomp, sol
