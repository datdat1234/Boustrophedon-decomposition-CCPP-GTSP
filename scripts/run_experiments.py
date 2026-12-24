"""Chạy toàn bộ thí nghiệm của Chủ đề 5 và lưu kết quả vào ``results/``.

Cách dùng:
    python scripts/run_experiments.py              # chạy tất cả
    python scripts/run_experiments.py exp1 exp4    # chỉ chạy một số thí nghiệm

Lưu ý: mọi bài toán dùng seed cố định; các phương pháp ngẫu nhiên (LNS/ACO)
chạy 30 lần với 30 seed khác nhau.
"""
from __future__ import annotations

import argparse
import csv
import math
import os
import sys
import time

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "src"))

import numpy as np  # noqa: E402

from bccpp.coverage import MODE_CALIPER, MODE_FULL, MODE_ORTHOGONAL, MODE_SINGLE  # noqa: E402
from bccpp.decomposition import boustrophedon_decompose  # noqa: E402
from bccpp.generator import (  # noqa: E402
    make_benchmark_set,
    make_scaling_set,
    random_polygon_with_holes,
)
from bccpp.gtsp import (  # noqa: E402
    aco_gtsp,
    gtsp_exact,
    gtsp_heuristic,
    gtsp_via_noon_bean_exact,
    lns_gtsp,
)
from bccpp.pipeline import (  # noqa: E402
    build_instance,
    compute_metrics,
    decompose_and_solve,
    gtsp_solve,
    tsp_baseline,
)
from bccpp.stats import mean_ci95, median_iqr, wilcoxon_signed_rank  # noqa: E402
from bccpp.tsp import solve_tsp, tour_cost  # noqa: E402

RESULTS = os.path.join(ROOT, "results")
os.makedirs(RESULTS, exist_ok=True)

SWATH = 8.0
BENCH_N = 30


def _write_csv(path, rows, fieldnames=None):
    if not rows:
        return
    if fieldnames is None:
        fieldnames = list(rows[0].keys())
    with open(path, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=fieldnames)
        w.writeheader()
        for r in rows:
            w.writerow(r)
    print(f"[saved] {os.path.relpath(path, ROOT)} ({len(rows)} rows)")


# ---------------------------------------------------------------------------
# exp1: so sánh phương pháp chính (TSP-fixed vs TSP-reopt vs GTSP-heuristic)
# ---------------------------------------------------------------------------
def exp1_methods():
    bench = make_benchmark_set(n_instances=BENCH_N, base_seed=1000)
    rows = []
    t0 = time.perf_counter()
    for inst in bench:
        poly = inst["polygon"]
        for method in ["tsp-fixed", "tsp-reopt", "gtsp-heuristic"]:
            dec, sol = decompose_and_solve(poly, SWATH, method=method, compute_metric=True,
                                           mode=MODE_FULL)
            rows.append(
                {
                    "inst": inst["id"],
                    "seed": inst["seed"],
                    "n_outer": inst["n_outer"],
                    "n_holes": inst["n_holes"],
                    "cells": len(dec.cells),
                    "method": method,
                    "length": round(sol.cycle_cost, 3),
                    "turns": sol.turns,
                    "coverage": round(sol.coverage, 5),
                    "overlap": round(sol.overlap, 5),
                    "t_decomp_ms": round(sol.t_decomp_ms, 3),
                    "t_option_ms": round(sol.t_option_ms, 3),
                    "t_solve_ms": round(sol.t_solve_ms, 3),
                    "t_total_ms": round(sol.t_decomp_ms + sol.t_option_ms + sol.t_solve_ms + sol.t_metrics_ms, 3),
                }
            )
    _write_csv(os.path.join(RESULTS, "exp1_methods.csv"), rows)

    # Tổng hợp + Wilcoxon ghép cặp theo từng instance (TSP-fixed vs GTSP-heuristic)
    summary = []
    by_method = {}
    for r in rows:
        by_method.setdefault(r["method"], []).append(r)
    for m, rs in by_method.items():
        lengths = [r["length"] for r in rs]
        turns = [r["turns"] for r in rs]
        covs = [r["coverage"] for r in rs]
        ovs = [r["overlap"] for r in rs]
        ts = [r["t_total_ms"] for r in rs]
        medL, q1L, q3L = median_iqr(lengths)
        medT, q1T, q3T = median_iqr(turns)
        summary.append(
            {
                "method": m,
                "n": len(rs),
                "length_median": round(medL, 2),
                "length_iqr": round(q3L - q1L, 2),
                "turns_median": round(medT, 2),
                "turns_iqr": round(q3T - q1T, 2),
                "coverage_mean": round(sum(covs) / len(covs), 5),
                "overlap_mean": round(sum(ovs) / len(ovs), 5),
                "time_median_ms": round(median_iqr(ts)[0], 3),
            }
        )
    _write_csv(os.path.join(RESULTS, "exp1_summary.csv"), summary)

    # Kiểm định Wilcoxon cho length và turns
    def pair(method_a, method_b):
        a = {r["inst"]: r for r in rows if r["method"] == method_a}
        b = {r["inst"]: r for r in rows if r["method"] == method_b}
        common = sorted(set(a) & set(b))
        la = [a[i]["length"] for i in common]
        lb = [b[i]["length"] for i in common]
        ta = [a[i]["turns"] for i in common]
        tb = [b[i]["turns"] for i in common]
        Wl, pl = wilcoxon_signed_rank(la, lb)
        Wt, pt = wilcoxon_signed_rank(ta, tb)
        save_a = sum(1 for i in common if b[i]["length"] < a[i]["length"])
        return {
            "compare": f"{method_b} vs {method_a}",
            "n": len(common),
            "length_W": round(Wl, 2),
            "length_p": round(pl, 5),
            "mean_saving_pct": round((1 - sum(lb) / sum(la)) * 100, 3),
            "wins_length": save_a,
            "turns_W": round(Wt, 2),
            "turns_p": round(pt, 5),
        }

    tests = [pair("tsp-fixed", "gtsp-heuristic"), pair("tsp-fixed", "tsp-reopt"),
             pair("tsp-reopt", "gtsp-heuristic")]
    _write_csv(os.path.join(RESULTS, "exp1_tests.csv"), tests)
    print(f"[exp1] done in {time.perf_counter()-t0:.1f}s")


# ---------------------------------------------------------------------------
# exp2: scaling (thời gian phân rã & giải theo kích thước bài toán)
# ---------------------------------------------------------------------------
def exp2_scaling():
    n_list = [8, 12, 16, 24, 32, 48, 64, 96, 128, 160, 192, 256]
    rows = []
    for n_outer in n_list:
        seeds = [0, 1, 2] if n_outer <= 128 else [0]
        for seed in seeds:
            poly = random_polygon_with_holes(seed, n_outer=n_outer, n_holes=2)
            dec = boustrophedon_decompose(poly)  # thời gian đo trong dec
            cells = len(dec.cells)
            # đo solve heuristic (single start) để giữ thời gian hợp lý
            sol = gtsp_solve(dec, SWATH, mode=MODE_FULL, solver="heuristic",
                             starts="single", max_rounds=8)
            rows.append(
                {
                    "seed": seed,
                    "n_outer": n_outer,
                    "n_vertices": n_outer + 2 * 8,
                    "n_slabs": dec.n_slabs,
                    "cells": cells,
                    "n_split": dec.n_split,
                    "n_merge": dec.n_merge,
                    "t_decomp_ms": round(dec.elapsed_ms, 4),
                    "t_option_ms": round(sol.t_option_ms, 4),
                    "t_solve_ms": round(sol.t_solve_ms, 4),
                }
            )
        print(f"  scaling n_outer={n_outer} done")
    _write_csv(os.path.join(RESULTS, "exp2_scaling.csv"), rows)

    # Fit log-log slope t ~ n^alpha cho thời gian phân rã (gộp mọi seed)
    rows_sorted = sorted(rows, key=lambda r: r["n_vertices"])
    xs = np.array([math.log(r["n_vertices"]) for r in rows_sorted])
    ydec = np.array([math.log(max(r["t_decomp_ms"], 1e-6)) for r in rows_sorted])
    ysol = np.array([math.log(max(r["t_solve_ms"], 1e-6)) for r in rows_sorted])
    slope_dec, inter_dec = np.polyfit(xs, ydec, 1)
    # solve scaling theo số tế bào
    xc = np.array([math.log(max(r["cells"], 1)) for r in rows_sorted])
    slope_sol, _ = np.polyfit(xc, ysol, 1)
    with open(os.path.join(RESULTS, "exp2_fits.csv"), "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=["quantity", "slope_exponent", "intercept"])
        w.writeheader()
        w.writerow({"quantity": "t_decomp ~ n^a", "slope_exponent": round(float(slope_dec), 3),
                    "intercept": round(float(inter_dec), 3)})
        w.writerow({"quantity": "t_solve ~ cells^a", "slope_exponent": round(float(slope_sol), 3),
                    "intercept": ""})
    print(f"[exp2] slopes: decomp~n^{slope_dec:.2f}, solve~cells^{slope_sol:.2f}")


# ---------------------------------------------------------------------------
# exp3: ablation (chọn hướng quét, độ rộng swath, 2-opt)
# ---------------------------------------------------------------------------
def exp3_ablation():
    bench = make_benchmark_set(n_instances=BENCH_N, base_seed=1000)
    # (a) chế độ hướng quét
    mode_rows = []
    for inst in bench:
        poly = inst["polygon"]
        for mode in [MODE_SINGLE, MODE_ORTHOGONAL, MODE_CALIPER, MODE_FULL]:
            dec, sol = decompose_and_solve(poly, SWATH, method="gtsp-heuristic",
                                           mode=mode, compute_metric=True)
            n_opt = sum(len(o) for o in [])  # placeholder
            mode_rows.append(
                {
                    "inst": inst["id"],
                    "cells": len(dec.cells),
                    "mode": mode,
                    "length": round(sol.cycle_cost, 3),
                    "turns": sol.turns,
                    "coverage": round(sol.coverage, 5),
                    "t_solve_ms": round(sol.t_solve_ms, 3),
                }
            )
    _write_csv(os.path.join(RESULTS, "exp3_ablation_modes.csv"), mode_rows)

    # Bảng tổng hợp + so sánh FULL vs SINGLE (Wilcoxon)
    summ = []
    rows_by_mode = {}
    for r in mode_rows:
        rows_by_mode.setdefault(r["mode"], []).append(r)
    for mode, rs in rows_by_mode.items():
        medL, q1L, q3L = median_iqr([r["length"] for r in rs])
        medT, q1T, q3T = median_iqr([r["turns"] for r in rs])
        summ.append(
            {
                "mode": mode,
                "length_median": round(medL, 2),
                "length_iqr": round(q3L - q1L, 2),
                "turns_median": round(medT, 2),
                "turns_iqr": round(q3T - q1T, 2),
                "coverage_mean": round(sum(r["coverage"] for r in rs) / len(rs), 5),
                "time_median_ms": round(median_iqr([r["t_solve_ms"] for r in rs])[0], 3),
            }
        )
    _write_csv(os.path.join(RESULTS, "exp3_ablation_modes_summary.csv"), summ)

    singles = {r["inst"]: r for r in rows_by_mode[MODE_SINGLE]}
    fulls = {r["inst"]: r for r in rows_by_mode[MODE_FULL]}
    common = sorted(set(singles) & set(fulls))
    W, p = wilcoxon_signed_rank([singles[i]["length"] for i in common],
                                [fulls[i]["length"] for i in common])
    with open(os.path.join(RESULTS, "exp3_ablation_modes_test.csv"), "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=["compare", "n", "W", "p", "mean_saving_pct"])
        w.writeheader()
        saving = (1 - sum(fulls[i]["length"] for i in common) / sum(singles[i]["length"] for i in common)) * 100
        w.writerow({"compare": "FULL vs SINGLE", "n": len(common), "W": round(W, 2),
                    "p": round(p, 5), "mean_saving_pct": round(saving, 3)})

    # (b) độ nhạy swath (10 instance đầu)
    sw_rows = []
    for inst in bench[:10]:
        poly = inst["polygon"]
        for sw in [4.0, 6.0, 8.0, 10.0, 12.0]:
            dec, sol = decompose_and_solve(poly, sw, method="gtsp-heuristic",
                                           mode=MODE_FULL, compute_metric=True)
            sw_rows.append(
                {
                    "inst": inst["id"],
                    "swath": sw,
                    "length": round(sol.cycle_cost, 3),
                    "turns": sol.turns,
                    "coverage": round(sol.coverage, 5),
                    "overlap": round(sol.overlap, 5),
                    "t_total_ms": round(sol.t_decomp_ms + sol.t_option_ms + sol.t_solve_ms + sol.t_metrics_ms, 3),
                }
            )
    _write_csv(os.path.join(RESULTS, "exp3_swath.csv"), sw_rows)

    # (c) ablation 2-opt cho baseline TSP
    opt_rows = []
    for inst in bench:
        dec = boustrophedon_decompose(inst["polygon"])
        m = len(dec.cells)
        cents = [c.centroid for c in dec.cells]
        dist = [[math.hypot(cents[i][0] - cents[j][0], cents[i][1] - cents[j][1]) for j in range(m)]
                for i in range(m)]
        c_nn, _ = solve_tsp(dist, try_all_starts=True, use_two_opt=False)
        c_2opt, _ = solve_tsp(dist, try_all_starts=True, use_two_opt=True)
        opt_rows.append({"inst": inst["id"], "cells": m,
                         "tsp_nn": round(c_nn, 3), "tsp_2opt": round(c_2opt, 3),
                         "improve_pct": round((1 - c_2opt / c_nn) * 100, 3)})
    _write_csv(os.path.join(RESULTS, "exp3_tsp_2opt.csv"), opt_rows)
    print("[exp3] done")


# ---------------------------------------------------------------------------
# exp4: optimality gap (GTSP heuristic/exact, TSP vs exact) trên instance nhỏ
# ---------------------------------------------------------------------------
def exp4_gap():
    bench = make_benchmark_set(n_instances=BENCH_N, base_seed=1000)
    rows = []
    for inst in bench:
        dec = boustrophedon_decompose(inst["polygon"])
        if len(dec.cells) > 8:
            continue
        # build instance full
        from bccpp.coverage import generate_all_options

        opts = generate_all_options(dec, SWATH, mode=MODE_FULL)
        ginst = build_instance(opts)
        if ginst.n > 48:
            continue
        ce, _ = gtsp_exact(ginst)
        ch, _ = gtsp_heuristic(ginst)
        cnb = None
        if ginst.n <= 12:
            try:
                cnb, _ = gtsp_via_noon_bean_exact(ginst)
            except Exception:
                cnb = None
        sol_tsp = tsp_baseline(dec, SWATH, reopt=False)
        rows.append(
            {
                "inst": inst["id"],
                "cells": len(dec.cells),
                "nodes": ginst.n,
                "gtsp_exact": round(ce, 3),
                "gtsp_noonbean": "" if cnb is None else round(cnb, 3),
                "gtsp_heur": round(ch, 3),
                "tsp_fixed": round(sol_tsp.cycle_cost, 3),
                "heur_gap_pct": round((ch - ce) / ce * 100, 4),
                "tsp_gap_pct": round((sol_tsp.cycle_cost - ce) / ce * 100, 4),
            }
        )
    _write_csv(os.path.join(RESULTS, "exp4_gap.csv"), rows)
    if rows:
        hg = [r["heur_gap_pct"] for r in rows]
        tg = [r["tsp_gap_pct"] for r in rows]
        print(f"[exp4] n={len(rows)} | heuristic gap: mean={sum(hg)/len(hg):.3f}% max={max(hg):.3f}% "
              f"| TSP gap: mean={sum(tg)/len(tg):.3f}% max={max(tg):.3f}%")


# ---------------------------------------------------------------------------
# exp5: metaheuristic (LNS, ACO) - 30 lần chạy
# ---------------------------------------------------------------------------
def exp5_metaheuristic():
    from bccpp.coverage import generate_all_options

    # chọn vài instance có số tế bào vừa phải (8-12)
    chosen = []
    for seed in range(2000, 2100):
        poly = random_polygon_with_holes(seed, n_outer=24, n_holes=2)
        dec = boustrophedon_decompose(poly)
        if 8 <= len(dec.cells) <= 12:
            chosen.append((seed, dec))
        if len(chosen) >= 3:
            break

    run_rows = []
    summary_rows = []
    for seed, dec in chosen:
        opts = generate_all_options(dec, SWATH, mode=MODE_FULL)
        ginst = build_instance(opts)
        ch, hseq = gtsp_heuristic(ginst)
        lns_vals, aco_vals, hist_final = [], [], []
        for r in range(30):
            c_lns, _ = lns_gtsp(ginst, seed=r, time_limit=0.15, init_seq=hseq)
            lns_vals.append(c_lns)
        for r in range(30):
            hist = []
            c_aco, _ = aco_gtsp(ginst, seed=r, n_iter=30, n_ants=12, init_seq=hseq, history=hist)
            aco_vals.append(c_aco)
            if r == 0:
                hist_final = hist
            run_rows.append({"inst_seed": seed, "run": r, "method": "aco", "cost": round(c_aco, 3)})
        for r, v in enumerate(lns_vals):
            run_rows.append({"inst_seed": seed, "run": r, "method": "lns", "cost": round(v, 3)})
        W, p = wilcoxon_signed_rank(lns_vals, aco_vals)
        ml, sl, lol, hil = mean_ci95(lns_vals)
        ma, sa, loa, hia = mean_ci95(aco_vals)
        summary_rows.append(
            {
                "inst_seed": seed,
                "cells": len(dec.cells),
                "heuristic": round(ch, 3),
                "lns_mean": round(ml, 3), "lns_std": round(sl, 3),
                "lns_best": round(min(lns_vals), 3),
                "aco_mean": round(ma, 3), "aco_std": round(sa, 3),
                "aco_best": round(min(aco_vals), 3),
                "lns_impr_pct": round((1 - ml / ch) * 100, 3),
                "aco_impr_pct": round((1 - ma / ch) * 100, 3),
                "wilcoxon_lns_vs_aco_W": round(W, 2),
                "wilcoxon_p": round(p, 5),
            }
        )
        # ghi lịch sử hội tụ ACO (run 0)
        with open(os.path.join(RESULTS, f"exp5_aco_conv_{seed}.csv"), "w", newline="", encoding="utf-8") as f:
            w = csv.DictWriter(f, fieldnames=["iter", "best_cost"])
            w.writeheader()
            for i, v in enumerate(hist_final):
                w.writerow({"iter": i + 1, "best_cost": round(v, 3)})
    _write_csv(os.path.join(RESULTS, "exp5_metaheuristic_runs.csv"), run_rows)
    _write_csv(os.path.join(RESULTS, "exp5_summary.csv"), summary_rows)
    print("[exp5] done")


# ---------------------------------------------------------------------------
# exp6: profiling thời gian các thành phần
# ---------------------------------------------------------------------------
def exp6_profiling():
    import cProfile
    import io
    import pstats

    rows = []
    cases = [("small", 16, 1), ("medium", 32, 2), ("large", 64, 3)]
    for name, n, h in cases:
        poly = random_polygon_with_holes(7, n_outer=n, n_holes=h)
        dec = boustrophedon_decompose(poly)
        _, sol = decompose_and_solve(poly, SWATH, method="gtsp-heuristic",
                                     mode=MODE_FULL, compute_metric=True)
        rows.append(
            {
                "case": name, "n_outer": n, "n_holes": h, "cells": len(dec.cells),
                "t_decomp_ms": round(sol.t_decomp_ms, 3),
                "t_option_ms": round(sol.t_option_ms, 3),
                "t_solve_ms": round(sol.t_solve_ms, 3),
                "t_metrics_ms": round(sol.t_metrics_ms, 3),
                "t_total_ms": round(sol.t_decomp_ms + sol.t_option_ms + sol.t_solve_ms + sol.t_metrics_ms, 3),
            }
        )
    _write_csv(os.path.join(RESULTS, "exp6_profiling.csv"), rows)

    # cProfile trên một instance trung bình
    poly = random_polygon_with_holes(11, n_outer=40, n_holes=2)
    pr = cProfile.Profile()
    pr.enable()
    decompose_and_solve(poly, SWATH, method="gtsp-heuristic", mode=MODE_FULL, compute_metric=True)
    pr.disable()
    s = io.StringIO()
    ps = pstats.Stats(pr, stream=s).sort_stats("cumulative")
    ps.print_stats(20)
    with open(os.path.join(RESULTS, "profiling.txt"), "w", encoding="utf-8") as f:
        f.write(s.getvalue())
    print("[exp6] done (results/profiling.txt)")


# ---------------------------------------------------------------------------
# exp7: số tế bào theo số lỗ và theo số đỉnh
# ---------------------------------------------------------------------------
def exp7_cells():
    rows = []
    for h in range(0, 5):
        for n in [16, 24, 32, 48]:
            for seed in [0, 1, 2]:
                poly = random_polygon_with_holes(seed, n_outer=n, n_holes=h)
                dec = boustrophedon_decompose(poly)
                rows.append({"n_holes": h, "n_outer": n, "seed": seed,
                             "cells": len(dec.cells), "n_split": dec.n_split,
                             "n_merge": dec.n_merge, "t_decomp_ms": round(dec.elapsed_ms, 3)})
    _write_csv(os.path.join(RESULTS, "exp7_cells.csv"), rows)
    print("[exp7] done")


# ---------------------------------------------------------------------------
# exp8: kiểm chứng Noon-Bean (GTSP -> ATSP) so với DP chính xác
# ---------------------------------------------------------------------------
def exp8_noonbean():
    from bccpp.gtsp import GTSPNode

    rows = []
    for t in range(25):
        rng = __import__("random").Random(t)
        m = 2 + (t % 3)
        k = 2 + ((t // 3) % 2)
        clusters = []
        for c in range(m):
            nodes = []
            for _ in range(k):
                e = (rng.uniform(0, 100), rng.uniform(0, 100))
                x = (rng.uniform(0, 100), rng.uniform(0, 100))
                nodes.append(GTSPNode(c, e, x, rng.uniform(1, 10)))
            clusters.append(nodes)
        inst = build_instance(clusters)
        ce, _ = gtsp_exact(inst)
        cn, _ = gtsp_via_noon_bean_exact(inst)
        rows.append({"case": t, "m": m, "k": k, "nodes": inst.n,
                     "exact": round(ce, 4), "noon_bean": round(cn, 4),
                     "abs_diff": round(abs(ce - cn), 8)})
    _write_csv(os.path.join(RESULTS, "exp8_noonbean.csv"), rows)
    print("[exp8] max abs diff =", max(r["abs_diff"] for r in rows))


EXPS = {
    "exp1": exp1_methods,
    "exp2": exp2_scaling,
    "exp3": exp3_ablation,
    "exp4": exp4_gap,
    "exp5": exp5_metaheuristic,
    "exp6": exp6_profiling,
    "exp7": exp7_cells,
    "exp8": exp8_noonbean,
}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("which", nargs="*", default=list(EXPS.keys()))
    args = ap.parse_args()
    for name in args.which:
        if name not in EXPS:
            print("unknown experiment:", name)
            continue
        print(f"=== {name}: {EXPS[name].__name__} ===")
        EXPS[name]()


if __name__ == "__main__":
    main()
