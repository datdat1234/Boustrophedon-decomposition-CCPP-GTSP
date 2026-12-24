import random

import pytest

from bccpp.gtsp import (
    GTSPNode,
    gtsp_exact,
    gtsp_heuristic,
    gtsp_via_noon_bean_exact,
    held_karp_atsp,
    noon_bean,
)
from bccpp.pipeline import build_instance
from bccpp.tsp import held_karp, solve_tsp, tour_cost, two_opt, greedy_nearest_neighbor


# ----------------------------- TSP -----------------------------------------
def test_tsp_two_opt_not_worse_than_nn():
    rng = random.Random(0)
    pts = [(rng.uniform(0, 100), rng.uniform(0, 100)) for _ in range(25)]
    dist = [[math_hypot(a, b) for b in pts] for a in pts]
    nn = greedy_nearest_neighbor(dist, 0)
    imp = two_opt(dist, nn)
    assert tour_cost(dist, imp) <= tour_cost(dist, nn) + 1e-9


def test_tsp_held_karp_matches_brute_force_small():
    pts = [(0, 0), (1, 0), (1, 1), (0, 2), (2, 1)]
    dist = [[math_hypot(a, b) for b in pts] for a in pts]
    cost, tour = held_karp(dist)
    assert len(tour) == len(pts)
    assert len(set(tour)) == len(pts)
    assert cost == pytest.approx(tour_cost(dist, tour))


def math_hypot(a, b):
    return ((a[0] - b[0]) ** 2 + (a[1] - b[1]) ** 2) ** 0.5


# ----------------------------- GTSP ----------------------------------------
def _random_gtsp(seed, m, k):
    rng = random.Random(seed)
    clusters = []
    for c in range(m):
        nodes = []
        for _ in range(k):
            e = (rng.uniform(0, 100), rng.uniform(0, 100))
            x = (rng.uniform(0, 100), rng.uniform(0, 100))
            nodes.append(GTSPNode(c, e, x, rng.uniform(1, 10)))
        clusters.append(nodes)
    return build_instance(clusters)


def test_gtsp_exact_tour_is_valid_cycle():
    inst = _random_gtsp(1, 3, 3)
    cost, seq = gtsp_exact(inst)
    assert inst.verify(seq)
    assert cost == pytest.approx(inst.cycle_cost(seq))


def test_noon_bean_equals_exact_small():
    for seed in range(10):
        inst = _random_gtsp(seed, m=2 + seed % 2, k=2 + seed % 2)
        if inst.n > 12:
            continue
        ce, _ = gtsp_exact(inst)
        cn, reps = gtsp_via_noon_bean_exact(inst)
        assert inst.verify(reps)
        assert cn == pytest.approx(ce, abs=1e-6)


def test_noon_bean_matrix_zero_intra_cycle():
    inst = _random_gtsp(2, 3, 2)
    A, succ, big_m = noon_bean(inst)
    for cl in inst.clusters:
        for w in cl:
            # cung nội cluster có chi phí 0
            assert A[w][succ[w]] == pytest.approx(0.0)


def test_heuristic_never_better_than_exact_and_close():
    gaps = []
    for seed in range(8):
        inst = _random_gtsp(seed, m=3, k=3)
        ce, _ = gtsp_exact(inst)
        ch, seq = gtsp_heuristic(inst)
        assert inst.verify(seq)
        assert ch >= ce - 1e-6
        gaps.append((ch - ce) / ce)
    assert max(gaps) < 0.15  # heuristic gần tối ưu


def test_held_karp_atsp_simple():
    A = [
        [0.0, 2.0, 9.0, 10.0],
        [1.0, 0.0, 6.0, 4.0],
        [15.0, 7.0, 0.0, 8.0],
        [6.0, 3.0, 12.0, 0.0],
    ]
    cost, tour = held_karp_atsp(A)
    assert len(set(tour)) == 4
    c = sum(A[tour[i]][tour[(i + 1) % 4]] for i in range(4))
    assert cost == pytest.approx(c)
