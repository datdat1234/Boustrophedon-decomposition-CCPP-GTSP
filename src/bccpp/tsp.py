"""TSP (đối xứng) cho baseline sắp thứ tự tế bào.

Gồm:
  * nearest neighbor (tham lam),
  * 2-opt (cải thiện cục bộ),
  * Held-Karp (quy hoạch động chính xác, instance nhỏ) làm mốc tối ưu.
"""
from __future__ import annotations

import math
from typing import List, Sequence, Tuple


def tour_cost(dist: Sequence[Sequence[float]], tour: Sequence[int]) -> float:
    n = len(tour)
    if n == 0:
        return 0.0
    return sum(dist[tour[i]][tour[(i + 1) % n]] for i in range(n))


def greedy_nearest_neighbor(
    dist: Sequence[Sequence[float]], start: int = 0
) -> List[int]:
    """Xây tour bằng láng giềng gần nhất, bắt đầu từ ``start``."""
    n = len(dist)
    if n <= 1:
        return list(range(n))
    visited = [False] * n
    tour = [start]
    visited[start] = True
    for _ in range(n - 1):
        last = tour[-1]
        best = -1
        best_d = float("inf")
        for j in range(n):
            if not visited[j] and dist[last][j] < best_d:
                best_d = dist[last][j]
                best = j
        tour.append(best)
        visited[best] = True
    return tour


def two_opt(dist: Sequence[Sequence[float]], tour: List[int], max_passes: int = 100) -> List[int]:
    """Cải thiện 2-opt cho TSP đối xứng, O(n^2) mỗi vòng."""
    n = len(tour)
    if n < 4:
        return list(tour)
    best = list(tour)
    best_cost = tour_cost(dist, best)
    improved = True
    passes = 0
    while improved and passes < max_passes:
        improved = False
        passes += 1
        for i in range(1, n - 1):
            for j in range(i + 1, n):
                a, b = best[i - 1], best[i]
                c, d = best[j], best[(j + 1) % n]
                delta = dist[a][c] + dist[b][d] - dist[a][b] - dist[c][d]
                if delta < -1e-9:
                    best[i : j + 1] = reversed(best[i : j + 1])
                    best_cost += delta
                    improved = True
    return best


def held_karp(dist: Sequence[Sequence[float]]) -> Tuple[float, List[int]]:
    """Held-Karp TSP đối xứng chính xác, O(n^2 2^n), dùng cho n <= ~15."""
    n = len(dist)
    if n <= 1:
        return 0.0, list(range(n))
    if n == 2:
        return dist[0][1] + dist[1][0], [0, 1]
    INF = float("inf")
    size = 1 << (n - 1)
    # dp[mask][j]: chi phí nhỏ nhất đi từ 0, thăm tập mask (đỉnh 1..n-1), kết thúc j
    dp = [[INF] * n for _ in range(size)]
    parent = [[-1] * n for _ in range(size)]
    for j in range(1, n):
        dp[1 << (j - 1)][j] = dist[0][j]
    for mask in range(size):
        row = dp[mask]
        for j in range(1, n):
            cj = row[j]
            if cj == INF:
                continue
            for k in range(1, n):
                bit = 1 << (k - 1)
                if mask & bit:
                    continue
                nm = mask | bit
                nd = cj + dist[j][k]
                if nd < dp[nm][k]:
                    dp[nm][k] = nd
                    parent[nm][k] = j
    full = size - 1
    best_cost = INF
    best_last = -1
    for j in range(1, n):
        c = dp[full][j] + dist[j][0]
        if c < best_cost:
            best_cost = c
            best_last = j
    # Truy vết
    order = []
    mask = full
    j = best_last
    while j != -1:
        order.append(j)
        pj = parent[mask][j]
        mask ^= 1 << (j - 1)
        j = pj
    order.reverse()
    tour = [0] + order
    return best_cost, tour


def solve_tsp(
    dist: Sequence[Sequence[float]],
    try_all_starts: bool = True,
    use_two_opt: bool = True,
) -> Tuple[float, List[int]]:
    """Heuristic TSP: NN (nhiều điểm bắt đầu) + 2-opt, trả về (cost, tour)."""
    n = len(dist)
    if n <= 1:
        return 0.0, list(range(n))
    starts = range(n) if try_all_starts else [0]
    best_tour = list(range(n))
    best_cost = float("inf")
    for s in starts:
        t = greedy_nearest_neighbor(dist, start=s)
        if use_two_opt:
            t = two_opt(dist, t)
        c = tour_cost(dist, t)
        if c < best_cost:
            best_cost = c
            best_tour = t
    return best_cost, best_tour
