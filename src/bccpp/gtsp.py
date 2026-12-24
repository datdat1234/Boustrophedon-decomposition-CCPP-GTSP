"""Mô hình GTSP cho CCPP và các bộ giải.

Mỗi tế bào = một cluster; mỗi phương án quét (hướng quét × chiều) = một nút
trong cluster đó. Chi phí chuyển từ nút ``u`` sang nút ``v``:

    W(u, v) = length(u) + || exit(u) - entry(v) ||

nhờ đó chi phí của một tour GTSP (chu trình) bằng đúng tổng độ dài đường phủ
(kể cả đoạn nối giữa các tế bào và trở về điểm đầu).

Bộ giải gồm:
  * ``gtsp_exact``   - quy hoạch động chính xác (instance nhỏ) làm mốc tối ưu.
  * ``noon_bean``    - quy dẫn GTSP -> ATSP (Noon & Bean 1993) + Held-Karp.
  * ``gtsp_heuristic`` - NN đa khởi đầu + tìm kiếm cục bộ (2-opt/or-opt/DP
                       chọn lại phương án) - thuật toán chính.
  * ``lns_gtsp``     - Large Neighborhood Search (metaheuristic, có yếu tố
                       ngẫu nhiên) cho thí nghiệm 30 lần chạy.
"""
from __future__ import annotations

import math
import random
import time
from dataclasses import dataclass, field
from typing import Any, Dict, List, Optional, Sequence, Tuple

INF = float("inf")


@dataclass
class GTSPNode:
    cell: int
    entry: Tuple[float, float]
    exit: Tuple[float, float]
    length: float
    payload: Any = None


class GTSPInstance:
    """Bài toán GTSP dạng bảng chi phí W (kích thước n x n)."""

    def __init__(self, clusters: List[List[GTSPNode]]):
        self.clusters_nodes = clusters
        self.m = len(clusters)
        self.nodes: List[GTSPNode] = []
        self.cluster_of: List[int] = []
        self.clusters: List[List[int]] = []
        idx = 0
        for ci, cl in enumerate(clusters):
            ids = []
            for node in cl:
                self.nodes.append(node)
                self.cluster_of.append(ci)
                ids.append(idx)
                idx += 1
            self.clusters.append(ids)
        self.n = len(self.nodes)
        self.W = self._build_cost()

    def _build_cost(self) -> List[List[float]]:
        n = self.n
        W = [[INF] * n for _ in range(n)]
        for i in range(n):
            ui = self.nodes[i]
            ex, ey = ui.exit
            li = ui.length
            for j in range(n):
                if self.cluster_of[i] == self.cluster_of[j]:
                    continue
                vj = self.nodes[j]
                W[i][j] = li + math.hypot(ex - vj.entry[0], ey - vj.entry[1])
        return W

    def cycle_cost(self, node_seq: Sequence[int]) -> float:
        k = len(node_seq)
        return sum(self.W[node_seq[i]][node_seq[(i + 1) % k]] for i in range(k))

    def verify(self, node_seq: Sequence[int]) -> bool:
        seen = [self.cluster_of[x] for x in node_seq]
        return len(set(seen)) == self.m and len(seen) == self.m


# ---------------------------------------------------------------------------
# Quy hoạch động chính xác (Held-Karp cho GTSP)
# ---------------------------------------------------------------------------
def gtsp_exact(inst: GTSPInstance) -> Tuple[float, List[int]]:
    """GTSP chính xác bằng DP theo tập cluster, O(m^2 * o^2 * 2^m)."""
    m = inst.m
    if m == 0:
        return 0.0, []
    if m == 1:
        best = min(inst.clusters[0], key=lambda v: inst.nodes[v].length)
        return inst.nodes[best].length, [best]

    W = inst.W
    others = list(range(1, m))
    K = len(others)
    size = 1 << K
    bit_of = {c: (1 << (c - 1)) for c in others}

    best_cost = INF
    best_tour: List[int] = []

    for s in inst.clusters[0]:
        # dp[mask] : dict node -> cost ; parent[mask] : dict node -> prev node
        dp: List[Dict[int, float]] = [dict() for _ in range(size)]
        parent: List[Dict[int, int]] = [dict() for _ in range(size)]
        for c in others:
            for w in inst.clusters[c]:
                dp[bit_of[c]][w] = W[s][w]
                parent[bit_of[c]][w] = -1
        for mask in range(size):
            layer = dp[mask]
            if not layer:
                continue
            for v, cv in layer.items():
                for c in others:
                    b = bit_of[c]
                    if mask & b:
                        continue
                    nm = mask | b
                    for w in inst.clusters[c]:
                        nd = cv + W[v][w]
                        old = dp[nm].get(w)
                        if old is None or nd < old:
                            dp[nm][w] = nd
                            parent[nm][w] = v
        full = size - 1
        for v, cv in dp[full].items():
            total = cv + W[v][s]
            if total < best_cost:
                best_cost = total
                # Truy vết
                seq = [v]
                mask = full
                cur = v
                while True:
                    p = parent[mask][cur]
                    if p == -1:
                        break
                    bit = bit_of[inst.cluster_of[cur]]
                    mask ^= bit
                    seq.append(p)
                    cur = p
                seq.append(s)
                seq.reverse()
                best_tour = seq
    return best_cost, best_tour


# ---------------------------------------------------------------------------
# Noon-Bean: GTSP -> ATSP
# ---------------------------------------------------------------------------
def noon_bean(inst: GTSPInstance) -> Tuple[List[List[float]], List[int], float]:
    """Quy dẫn GTSP -> ATSP (Noon & Bean 1993).

    * Trong mỗi cluster thêm chu trình cung 0 chi phí theo thứ tự nút.
    * Với mỗi cung liên cluster (u, w) chi phí c(u,w): thêm cung ATSP
      ``(u, succ(w))`` với chi phí ``c(u,w) + M`` (succ là nút kế tiếp trong
      cluster của w). Đại diện GTSP của một cluster là nút *ra* của cluster
      trong tour ATSP nên quy dẫn bảo toàn chi phí.

    Số hạng lớn ``M`` cộng vào mọi cung liên cluster buộc tour ATSP tối ưu
    dùng đúng ``m`` cung liên cluster (mỗi cluster một khối liên tục), vì
    một tour chia cắt cluster sẽ dùng nhiều hơn ``m`` cung liên cluster.

    Trả về ``(A, successor, M)``. Chi phí GTSP = chi phí ATSP tối ưu - m*M.
    """
    n = inst.n
    succ = [0] * n
    for cl in inst.clusters:
        k = len(cl)
        for pos, w in enumerate(cl):
            succ[w] = cl[(pos + 1) % k]
    A = [[INF] * n for _ in range(n)]
    for cl in inst.clusters:
        k = len(cl)
        for pos, w in enumerate(cl):
            A[w][cl[(pos + 1) % k]] = 0.0
    finite = [inst.W[i][j] for i in range(n) for j in range(n) if inst.W[i][j] < INF]
    big_m = (sum(finite) / len(finite) if finite else 1.0) * n * 2.0 + 1.0
    for u in range(n):
        cu = inst.cluster_of[u]
        for w in range(n):
            if inst.cluster_of[w] == cu:
                continue
            cuw = inst.W[u][w]
            if cuw == INF:
                continue
            tgt = succ[w]
            val = cuw + big_m
            if val < A[u][tgt]:
                A[u][tgt] = val
    return A, succ, big_m


def held_karp_atsp(A: Sequence[Sequence[float]]) -> Tuple[float, List[int]]:
    """Held-Karp ATSP chính xác, O(n^2 2^n), n <= ~13."""
    n = len(A)
    if n <= 1:
        return 0.0, list(range(n))
    size = 1 << n
    dp = [[INF] * n for _ in range(size)]
    parent = [[-1] * n for _ in range(size)]
    dp[1][0] = 0.0
    for mask in range(1, size):
        row = dp[mask]
        for j in range(n):
            cj = row[j]
            if cj == INF:
                continue
            for k in range(n):
                bit = 1 << k
                if mask & bit:
                    continue
                nd = cj + A[j][k]
                nm = mask | bit
                if nd < dp[nm][k]:
                    dp[nm][k] = nd
                    parent[nm][k] = j
    full = size - 1
    best_cost = INF
    best_last = -1
    for j in range(1, n):
        c = dp[full][j] + A[j][0]
        if c < best_cost:
            best_cost = c
            best_last = j
    order = []
    mask = full
    j = best_last
    while j != -1:
        order.append(j)
        pj = parent[mask][j]
        mask ^= 1 << j
        j = pj
    order.reverse()
    # order bắt đầu từ 0
    return best_cost, order


def gtsp_via_noon_bean_exact(inst: GTSPInstance) -> Tuple[float, List[int]]:
    """Giải GTSP bằng Noon-Bean + Held-Karp ATSP (dùng để kiểm chứng)."""
    A, _succ, big_m = noon_bean(inst)
    cost, tour = held_karp_atsp(A)
    reps = extract_representatives(inst, tour)
    return cost - inst.m * big_m, reps


def extract_representatives(inst: GTSPInstance, atsp_tour: Sequence[int]) -> List[int]:
    """Từ tour ATSP lấy đại diện mỗi cluster (nút rời cluster)."""
    n = len(atsp_tour)
    reps: List[int] = []
    for i in range(n):
        u = atsp_tour[i]
        v = atsp_tour[(i + 1) % n]
        if inst.cluster_of[u] != inst.cluster_of[v]:
            reps.append(u)
    return reps


# ---------------------------------------------------------------------------
# Heuristic GTSP: NN đa khởi đầu + tìm kiếm cục bộ
# ---------------------------------------------------------------------------
def _constructive_nn(inst: GTSPInstance, start_node: int) -> List[int]:
    W = inst.W
    visited = {inst.cluster_of[start_node]}
    seq = [start_node]
    cur = start_node
    while len(visited) < inst.m:
        best_v = -1
        best_d = INF
        for c in range(inst.m):
            if c in visited:
                continue
            for v in inst.clusters[c]:
                d = W[cur][v]
                if d < best_d:
                    best_d = d
                    best_v = v
        visited.add(inst.cluster_of[best_v])
        seq.append(best_v)
        cur = best_v
    return seq


def reopt_options(inst: GTSPInstance, cluster_order: Sequence[int]) -> Tuple[float, List[int]]:
    """Với thứ tự cluster cố định, chọn lại phương án tối ưu (DP chu trình)."""
    m = len(cluster_order)
    W = inst.W
    best_total = INF
    best_seq: List[int] = []
    c0 = cluster_order[0]
    for s in inst.clusters[c0]:
        # best[ci][w] chi phí từ s tới node w tại cluster_order[ci]
        layers: List[Dict[int, float]] = []
        parents: List[Dict[int, int]] = []
        first = {w: W[s][w] for w in inst.clusters[cluster_order[1]]}
        layers.append({s: 0.0})
        parents.append({s: -1})
        layers.append(first)
        parents.append({w: s for w in first})
        for ci in range(2, m):
            prev = layers[-1]
            cur: Dict[int, float] = {}
            par: Dict[int, int] = {}
            for w in inst.clusters[cluster_order[ci]]:
                bv = INF
                bprev = -1
                for v, cv in prev.items():
                    nd = cv + W[v][w]
                    if nd < bv:
                        bv = nd
                        bprev = v
                cur[w] = bv
                par[w] = bprev
            layers.append(cur)
            parents.append(par)
        last = layers[-1]
        for w, cw in last.items():
            total = cw + W[w][s]
            if total < best_total:
                best_total = total
                seq = [w]
                ci = m - 1
                cur = w
                while ci > 0:
                    cur = parents[ci][cur]
                    ci -= 1
                    seq.append(cur)
                seq.reverse()
                best_seq = seq
    return best_total, best_seq


def _best_reopt(inst: GTSPInstance, node_seq: Sequence[int]) -> Tuple[float, List[int]]:
    order = [inst.cluster_of[v] for v in node_seq]
    return reopt_options(inst, order)


def _local_search(inst: GTSPInstance, seq: List[int], max_rounds: int = 60) -> List[int]:
    """Tìm kiếm cục bộ: tái tối ưu phương án + 2-opt + or-opt + swap.

    Vì GTSP là bất đối xứng, đảo một đoạn làm đổi cả chi phí các cung bên
    trong, nên ta đánh giá đầy đủ ``cycle_cost`` cho mỗi ứng viên.
    """
    m = inst.m
    cur_cost, cur = _best_reopt(inst, seq)
    if m <= 3:
        return cur

    for _round in range(max_rounds):
        best_cost = cur_cost
        best_candidate: Optional[List[int]] = None

        # (1) 2-opt: đảo đoạn [i..j]
        for i in range(m - 1):
            for j in range(i + 1, m):
                arr = cur[:i] + cur[i : j + 1][::-1] + cur[j + 1 :]
                c = inst.cycle_cost(arr)
                if c < best_cost - 1e-9:
                    best_cost = c
                    best_candidate = arr

        # (2) relocate (or-opt): dời một node tới vị trí khác
        for i in range(m):
            u = cur[i]
            rest = cur[:i] + cur[i + 1 :]
            for pos in range(len(rest) + 1):
                if pos == i:
                    continue
                arr = rest[:pos] + [u] + rest[pos:]
                c = inst.cycle_cost(arr)
                if c < best_cost - 1e-9:
                    best_cost = c
                    best_candidate = arr

        # (3) swap hai vị trí
        for i in range(m - 1):
            for j in range(i + 1, m):
                arr = cur[:]
                arr[i], arr[j] = arr[j], arr[i]
                c = inst.cycle_cost(arr)
                if c < best_cost - 1e-9:
                    best_cost = c
                    best_candidate = arr

        if best_candidate is None:
            break
        cur_cost, cur = _best_reopt(inst, best_candidate)
    return cur


def gtsp_heuristic(
    inst: GTSPInstance,
    max_rounds: int = 60,
    starts: str = "multi",
) -> Tuple[float, List[int]]:
    """Heuristic GTSP chính: NN đa khởi đầu + tìm kiếm cục bộ.

    ``starts='multi'``: toàn bộ nút của cluster nhỏ nhất cộng mỗi cluster
    khác một nút; ``starts='single'``: một điểm bắt đầu duy nhất (dùng cho
    thí nghiệm scaling cho kích thước lớn).
    """
    best_cost = INF
    best_seq: List[int] = []
    smallest = min(range(inst.m), key=lambda c: len(inst.clusters[c]))
    if starts == "single":
        start_nodes = [min(inst.clusters[smallest], key=lambda x: inst.nodes[x].length)]
    else:
        start_nodes = list(inst.clusters[smallest])
        for ci in range(inst.m):
            if ci == smallest:
                continue
            start_nodes.append(min(inst.clusters[ci], key=lambda x: inst.nodes[x].length))
    for s in start_nodes:
        seq = _constructive_nn(inst, s)
        seq = _local_search(inst, seq, max_rounds=max_rounds)
        c = inst.cycle_cost(seq)
        if c < best_cost:
            best_cost = c
            best_seq = seq
    return best_cost, best_seq


# ---------------------------------------------------------------------------
# Large Neighborhood Search (metaheuristic có yếu tố ngẫu nhiên)
# ---------------------------------------------------------------------------
def lns_gtsp(
    inst: GTSPInstance,
    seed: int = 0,
    time_limit: float = 2.0,
    destroy_frac: float = 0.3,
    init_seq: Optional[Sequence[int]] = None,
) -> Tuple[float, List[int]]:
    """LNS: phá vỡ k cluster ngẫu nhiên rồi chèn lại tham lam (tối ưu p.pháp).

    Trả về (cost, seq). Dùng cho thí nghiệm 30 lần chạy.
    """
    rng = random.Random(seed)
    m = inst.m
    W = inst.W
    if init_seq is not None:
        best = list(init_seq)
    else:
        best = _local_search(inst, _constructive_nn(inst, rng.choice(inst.clusters[0])), 10)
    best_cost = inst.cycle_cost(best)
    cur, cur_cost = best, best_cost
    t0 = time.perf_counter()
    k = max(1, int(round(destroy_frac * m)))

    while time.perf_counter() - t0 < time_limit:
        # Phá vỡ: chọn k cluster ngẫu nhiên bỏ ra
        removed_pos = set(rng.sample(range(m), min(k, m - 1)))
        kept = [cur[i] for i in range(m) if i not in removed_pos]
        removed_clusters = [inst.cluster_of[cur[i]] for i in removed_pos]
        # Sửa: chèn lại từng cluster bị bỏ vào vị trí/nút tốt nhất
        seq = kept
        rng.shuffle(removed_clusters)
        for c in removed_clusters:
            best_ins = None
            best_ins_cost = INF
            for pos in range(len(seq) + 1):
                for v in inst.clusters[c]:
                    arr = seq[:pos] + [v] + seq[pos:]
                    cc = inst.cycle_cost(arr)
                    if cc < best_ins_cost:
                        best_ins_cost = cc
                        best_ins = arr
            seq = best_ins
        # Tối ưu lại phương án cho thứ tự mới
        _c, seq = _best_reopt(inst, seq)
        c_cost = inst.cycle_cost(seq)
        if c_cost < best_cost - 1e-9:
            best_cost = c_cost
            best = seq
            cur, cur_cost = seq, c_cost
        elif c_cost < cur_cost + 1e-9:  # chấp nhận theo ngưỡng đơn giản
            cur, cur_cost = seq, c_cost
    return best_cost, best


def aco_gtsp(
    inst: GTSPInstance,
    seed: int = 0,
    n_ants: int = 12,
    n_iter: int = 40,
    alpha: float = 1.0,
    beta: float = 2.0,
    rho: float = 0.2,
    q: float = 1.0,
    init_seq: Optional[Sequence[int]] = None,
    history: Optional[List[float]] = None,
) -> Tuple[float, List[int]]:
    """Ant Colony Optimization cho GTSP (metaheuristic, có yếu tố ngẫu nhiên)."""
    rng = random.Random(seed)
    m = inst.m
    W = inst.W
    # Khởi tạo pheromone theo độ nghịch đảo chi phí (chuẩn hoá)
    finite = [W[i][j] for i in range(inst.n) for j in range(inst.n) if W[i][j] < INF]
    scale = sum(finite) / len(finite) if finite else 1.0
    phe = [[1.0 / (W[i][j] + 1e-9) if W[i][j] < INF else 0.0 for j in range(inst.n)] for i in range(inst.n)]
    best_seq: List[int] = []
    best_cost = INF

    for it in range(n_iter):
        for _ in range(n_ants):
            # Chọn nút khởi đầu ngẫu nhiên
            start = rng.choice(range(inst.n))
            visited_cluster = {inst.cluster_of[start]}
            seq = [start]
            cur = start
            while len(visited_cluster) < m:
                cands: List[Tuple[int, float]] = []
                tot = 0.0
                for c in range(m):
                    if c in visited_cluster:
                        continue
                    for v in inst.clusters[c]:
                        w = W[cur][v]
                        if w >= INF:
                            continue
                        val = (phe[cur][v] ** alpha) * ((1.0 / (w + 1e-9)) ** beta)
                        cands.append((v, val))
                        tot += val
                if not cands:
                    break
                r = rng.random() * tot
                acc = 0.0
                chosen = cands[-1][0]
                for v, val in cands:
                    acc += val
                    if acc >= r:
                        chosen = v
                        break
                visited_cluster.add(inst.cluster_of[chosen])
                seq.append(chosen)
                cur = chosen
            cost = inst.cycle_cost(seq)
            if cost < best_cost:
                best_cost = cost
                best_seq = seq
        # Bay hơi
        for i in range(inst.n):
            pi = phe[i]
            for j in range(inst.n):
                if pi[j] > 0:
                    pi[j] *= (1.0 - rho)
        # Cập nhật theo lời giải tốt nhất
        if best_seq:
            deposit = q / (best_cost + 1e-9)
            for i in range(m):
                u = best_seq[i]
                v = best_seq[(i + 1) % m]
                phe[u][v] += deposit
        if history is not None:
            history.append(best_cost)
    if init_seq is not None:
        c0 = inst.cycle_cost(init_seq)
        if c0 < best_cost:
            best_cost, best_seq = c0, list(init_seq)
    return best_cost, best_seq
