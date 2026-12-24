"""Sinh các hình minh hoạ / biểu đồ kết quả vào ``results/figures/``.

Cách dùng: python scripts/make_figures.py
"""
from __future__ import annotations

import csv
import math
import os
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "src"))

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

from bccpp.coverage import MODE_FULL  # noqa: E402
from bccpp.decomposition import boustrophedon_decompose  # noqa: E402
from bccpp.generator import random_polygon_with_holes  # noqa: E402
from bccpp.pipeline import decompose_and_solve  # noqa: E402

RESULTS = os.path.join(ROOT, "results")
FIGDIR = os.path.join(RESULTS, "figures")
os.makedirs(FIGDIR, exist_ok=True)

plt.rcParams.update(
    {
        "font.family": ["Arial", "DejaVu Sans"],
        "font.size": 11,
        "axes.grid": True,
        "grid.alpha": 0.3,
        "figure.dpi": 130,
    }
)


def read_csv(name):
    path = os.path.join(RESULTS, name)
    with open(path, encoding="utf-8") as f:
        return list(csv.DictReader(f))


def fnum(rows, key):
    return np.array([float(r[key]) for r in rows])


# ---------------------------------------------------------------------------
def fig_scaling():
    rows = read_csv("exp2_scaling.csv")
    n = fnum(rows, "n_vertices")
    tdec = fnum(rows, "t_decomp_ms")
    nc = fnum(rows, "cells")
    tsol = fnum(rows, "t_solve_ms")

    fig, ax = plt.subplots(1, 3, figsize=(15, 4.2))

    # (a) thời gian phân rã theo n (log-log)
    ax[0].scatter(n, tdec, s=18, alpha=0.7, label="đo được")
    order = np.argsort(n)
    xs = n[order]
    slope, intercept = np.polyfit(np.log(n), np.log(np.maximum(tdec, 1e-6)), 1)
    fit = np.exp(intercept) * np.power(np.sort(n), slope)
    ax[0].plot(np.sort(n), fit, "r-", label=f"fit: n^{slope:.2f}")
    ref = tdec.min() * (np.sort(n) / n.min()) * np.log2(np.maximum(np.sort(n), 2)) / math.log2(max(n.min(), 2))
    ax[0].plot(np.sort(n), ref, "g--", alpha=0.7, label="~ n log n")
    ax[0].set_xscale("log")
    ax[0].set_yscale("log")
    ax[0].set_xlabel("số đỉnh n")
    ax[0].set_ylabel("thời gian phân rã (ms)")
    ax[0].set_title("(a) Phân rã sweep-line ~ O(n log n)")
    ax[0].legend(fontsize=8)

    # (b) số tế bào theo n
    ax[1].scatter(n, nc, s=18, alpha=0.7)
    ax[1].set_xscale("log")
    ax[1].set_xlabel("số đỉnh n")
    ax[1].set_ylabel("số tế bào")
    ax[1].set_title("(b) Số tế bào theo n")

    # (c) thời gian giải GTSP theo số tế bào (log-log)
    ax[2].scatter(nc, tsol, s=18, alpha=0.7, label="đo được")
    slope2, int2 = np.polyfit(np.log(nc), np.log(np.maximum(tsol, 1e-6)), 1)
    xs2 = np.sort(nc)
    ax[2].plot(xs2, np.exp(int2) * np.power(xs2, slope2), "r-", label=f"fit: m^{slope2:.2f}")
    ax[2].set_xscale("log")
    ax[2].set_yscale("log")
    ax[2].set_xlabel("số tế bào m")
    ax[2].set_ylabel("thời gian giải (ms)")
    ax[2].set_title("(c) Giải GTSP heuristic theo m")
    ax[2].legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(os.path.join(FIGDIR, "fig1_scaling.png"), bbox_inches="tight")
    plt.close(fig)


def fig_methods():
    rows = read_csv("exp1_methods.csv")
    methods = ["tsp-fixed", "tsp-reopt", "gtsp-heuristic"]
    labels = {"tsp-fixed": "TSP-fixed", "tsp-reopt": "TSP + chọn hướng", "gtsp-heuristic": "GTSP (joint)"}
    data_len = [[float(r["length"]) for r in rows if r["method"] == m] for m in methods]
    data_turns = [[float(r["turns"]) for r in rows if r["method"] == m] for m in methods]

    fig, ax = plt.subplots(1, 3, figsize=(15, 4.2))
    bp1 = ax[0].boxplot(data_len, tick_labels=[labels[m] for m in methods], patch_artist=True)
    for patch in bp1["boxes"]:
        patch.set_facecolor("#9ecae1")
    ax[0].set_ylabel("độ dài tour (đơn vị)")
    ax[0].set_title("(a) Độ dài đường phủ (thấp hơn = tốt)")

    bp2 = ax[1].boxplot(data_turns, tick_labels=[labels[m] for m in methods], patch_artist=True)
    for patch in bp2["boxes"]:
        patch.set_facecolor("#fdae6b")
    ax[1].set_ylabel("số lần quay")
    ax[1].set_title("(b) Số lần quay (thấp hơn = tốt)")

    # coverage / overlap mean
    cov = [np.mean([float(r["coverage"]) for r in rows if r["method"] == m]) * 100 for m in methods]
    ov = [np.mean([float(r["overlap"]) for r in rows if r["method"] == m]) * 100 for m in methods]
    x = np.arange(len(methods))
    ax[2].bar(x - 0.2, cov, width=0.4, label="coverage %", color="#74c476")
    ax[2].bar(x + 0.2, ov, width=0.4, label="overlap %", color="#bcbddc")
    ax[2].set_xticks(x)
    ax[2].set_xticklabels([labels[m] for m in methods])
    ax[2].set_ylabel("%")
    ax[2].set_title("(c) Coverage & overlap trung bình")
    ax[2].legend(fontsize=8)
    for xi, c in zip(x, cov):
        ax[2].text(xi - 0.2, c + 0.3, f"{c:.2f}", ha="center", fontsize=8)
    ax[2].set_ylim(0, 115)
    fig.tight_layout()
    fig.savefig(os.path.join(FIGDIR, "fig2_methods.png"), bbox_inches="tight")
    plt.close(fig)


def fig_modes():
    rows = read_csv("exp3_ablation_modes.csv")
    modes = ["single", "orthogonal", "caliper", "full"]
    labels = {"single": "một hướng", "orthogonal": "{0,90}", "caliper": "caliper", "full": "đầy đủ"}
    data_len = [[float(r["length"]) for r in rows if r["mode"] == m] for m in modes]
    data_turns = [[float(r["turns"]) for r in rows if r["mode"] == m] for m in modes]
    fig, ax = plt.subplots(1, 2, figsize=(11, 4.2))
    bp1 = ax[0].boxplot(data_len, tick_labels=[labels[m] for m in modes], patch_artist=True)
    for patch in bp1["boxes"]:
        patch.set_facecolor("#9ecae1")
    ax[0].set_ylabel("độ dài tour")
    ax[0].set_title("(a) Độ dài theo chế độ hướng quét")
    bp2 = ax[1].boxplot(data_turns, tick_labels=[labels[m] for m in modes], patch_artist=True)
    for patch in bp2["boxes"]:
        patch.set_facecolor("#fdae6b")
    ax[1].set_ylabel("số lần quay")
    ax[1].set_title("(b) Số lần quay theo chế độ")
    fig.tight_layout()
    fig.savefig(os.path.join(FIGDIR, "fig3_modes.png"), bbox_inches="tight")
    plt.close(fig)


def fig_swath():
    rows = read_csv("exp3_swath.csv")
    sw = fnum(rows, "swath")
    length = fnum(rows, "length")
    turns = fnum(rows, "turns")
    cov = fnum(rows, "coverage") * 100
    ov = fnum(rows, "overlap") * 100
    fig, ax = plt.subplots(1, 2, figsize=(12, 4.2))
    for u in np.unique(sw):
        mask = sw == u
        ax[0].scatter([u] * int(mask.sum()), length[mask], s=18, alpha=0.6)
    # đường trung bình
    us = np.unique(sw)
    ax[0].plot(us, [np.mean(length[sw == u]) for u in us], "r-o", label="trung bình")
    ax[0].set_xlabel("swath (độ rộng vệt phủ)")
    ax[0].set_ylabel("độ dài tour")
    ax[0].set_title("(a) Độ dài theo swath (lý thuyết ~ Diện tích/swath)")
    ax[0].legend()

    ax[1].plot(us, [np.mean(turns[sw == u]) for u in us], "b-o", label="số lần quay")
    ax[1].plot(us, [np.mean(ov[sw == u]) for u in us], "g-s", label="overlap %")
    ax[1].plot(us, [np.mean(cov[sw == u]) for u in us], "k--", label="coverage %")
    ax[1].set_xlabel("swath")
    ax[1].set_ylabel("giá trị")
    ax[1].set_title("(b) Số lần quay, overlap, coverage theo swath")
    ax[1].legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(os.path.join(FIGDIR, "fig4_swath.png"), bbox_inches="tight")
    plt.close(fig)


def fig_gap():
    rows = read_csv("exp4_gap.csv")
    inst = [r["inst"] for r in rows]
    heur = fnum(rows, "heur_gap_pct")
    tsp = fnum(rows, "tsp_gap_pct")
    x = np.arange(len(inst))
    fig, ax = plt.subplots(figsize=(10, 4.2))
    ax.bar(x - 0.2, tsp, width=0.4, label="TSP-fixed so với tối ưu", color="#fdae6b")
    ax.bar(x + 0.2, heur, width=0.4, label="GTSP heuristic so với tối ưu", color="#3182bd")
    ax.set_xticks(x)
    ax.set_xticklabels([f"#{i}" for i in inst])
    ax.set_xlabel("instance nhỏ (số tế bào ≤ 8)")
    ax.set_ylabel("optimality gap (%)")
    ax.set_title("Optimality gap so với GTSP tối ưu (DP chính xác)")
    ax.legend()
    fig.tight_layout()
    fig.savefig(os.path.join(FIGDIR, "fig5_gap.png"), bbox_inches="tight")
    plt.close(fig)


def fig_meta():
    summ = read_csv("exp5_summary.csv")
    seeds = [r["inst_seed"] for r in summ]
    x = np.arange(len(seeds))
    heur = fnum(summ, "heuristic")
    lns_m = fnum(summ, "lns_mean")
    lns_s = fnum(summ, "lns_std")
    aco_m = fnum(summ, "aco_mean")
    aco_s = fnum(summ, "aco_std")
    fig, ax = plt.subplots(1, 2, figsize=(13, 4.2))
    w = 0.25
    ax[0].bar(x - w, heur, width=w, label="heuristic", color="#9ecae1")
    ax[0].bar(x, lns_m, yerr=lns_s, width=w, label="LNS (30 lần)", color="#74c476", capsize=3)
    ax[0].bar(x + w, aco_m, yerr=aco_s, width=w, label="ACO (30 lần)", color="#fdae6b", capsize=3)
    ax[0].set_xticks(x)
    ax[0].set_xticklabels([f"seed {s}" for s in seeds])
    ax[0].set_ylabel("chi phí tour")
    ax[0].set_title("(a) So sánh metaheuristic (30 lần chạy)")
    ax[0].legend(fontsize=8)
    # zoom y-range to show differences
    lo = min(np.min(heur), np.min(lns_m), np.min(aco_m))
    hi = max(np.max(heur), np.max(lns_m), np.max(aco_m))
    ax[0].set_ylim(lo * 0.985, hi * 1.005)

    # convergence ACO (first seed)
    conv_path = None
    for s in seeds:
        p = os.path.join(RESULTS, f"exp5_aco_conv_{s}.csv")
        if os.path.exists(p):
            conv_path = p
            break
    if conv_path:
        crow = read_csv(os.path.basename(conv_path))
        it = fnum(crow, "iter")
        bc = fnum(crow, "best_cost")
        ax[1].plot(it, bc, "o-", color="#e6550d")
        ax[1].set_xlabel("vòng lặp ACO")
        ax[1].set_ylabel("best cost")
        ax[1].set_title("(b) Hội tụ ACO (một lần chạy)")
    fig.tight_layout()
    fig.savefig(os.path.join(FIGDIR, "fig6_meta.png"), bbox_inches="tight")
    plt.close(fig)


def fig_cells_holes():
    rows = read_csv("exp7_cells.csv")
    holes = fnum(rows, "n_holes")
    cells = fnum(rows, "cells")
    fig, ax = plt.subplots(figsize=(8, 4.2))
    us = np.unique(holes)
    ax.plot(us, [np.mean(cells[holes == u]) for u in us], "o-", color="#3182bd", label="trung bình")
    for u in us:
        ax.scatter([u] * int((holes == u).sum()), cells[holes == u], s=15, alpha=0.5)
    ax.set_xlabel("số lỗ")
    ax.set_ylabel("số tế bào")
    ax.set_xlabel("số lỗ trong đa giác")
    ax.set_title("Số tế bào tăng theo số lỗ (mỗi lỗ gây thêm split/merge)")
    ax.legend()
    fig.tight_layout()
    fig.savefig(os.path.join(FIGDIR, "fig7_cells_holes.png"), bbox_inches="tight")
    plt.close(fig)


def fig_demo():
    # Cùng một đa giác: TSP-fixed (trái) vs GTSP (phải)
    poly = random_polygon_with_holes(3, n_outer=22, n_holes=2, hole_vertices=8)
    swath = 8.0
    dec = boustrophedon_decompose(poly)
    _, sol_t = decompose_and_solve(poly, swath, method="tsp-fixed", compute_metric=True)
    _, sol_g = decompose_and_solve(poly, swath, method="gtsp-heuristic", mode=MODE_FULL,
                                   compute_metric=True)

    fig, ax = plt.subplots(1, 2, figsize=(15, 6.5))
    for a, sol, title in [
        (ax[0], sol_t, f"TSP-fixed: L={sol_t.cycle_cost:.0f}, turns={sol_t.turns}"),
        (ax[1], sol_g, f"GTSP: L={sol_g.cycle_cost:.0f}, turns={sol_g.turns}"),
    ]:
        # tô tế bào
        cmap = plt.get_cmap("Pastel1")
        for i, c in enumerate(dec.cells):
            xs = [p[0] for p in c.polygon] + [c.polygon[0][0]]
            ys = [p[1] for p in c.polygon] + [c.polygon[0][1]]
            a.fill(xs, ys, color=cmap(i % 9), alpha=0.55, edgecolor="gray", linewidth=0.6)
            cx, cy = c.centroid
            a.text(cx, cy, str(i), ha="center", va="center", fontsize=8, color="black")
        # biên đa giác + lỗ
        ox = [p[0] for p in poly.outer] + [poly.outer[0][0]]
        oy = [p[1] for p in poly.outer] + [poly.outer[0][1]]
        a.plot(ox, oy, "k-", linewidth=1.4)
        for h in poly.holes:
            hx = [p[0] for p in h] + [h[0][0]]
            hy = [p[1] for p in h] + [h[0][1]]
            a.plot(hx, hy, "k-", linewidth=1.4)
        # đường đi
        px = [p[0] for p in sol.path_points]
        py = [p[1] for p in sol.path_points]
        a.plot(px, py, "-", color="#1f4e9c", linewidth=1.1, alpha=0.85, label="đường phủ")
        # điểm vào/ra từng tế bào
        for o in sol.options:
            a.plot([o.entry[0]], [o.entry[1]], "o", color="green", ms=4)
            a.plot([o.exit[0]], [o.exit[1]], "x", color="red", ms=5)
        a.set_aspect("equal")
        a.set_title(title)
        a.set_xlim(min(ox) - 5, max(ox) + 5)
        a.set_ylim(min(oy) - 5, max(oy) + 5)
        a.grid(False)
    ax[0].legend(loc="upper right", fontsize=8)
    ax[1].legend(loc="upper right", fontsize=8)
    fig.suptitle("Boustrophedon decomposition + đường phủ (xanh: điểm vào, đỏ: điểm ra)", fontsize=12)
    fig.tight_layout()
    fig.savefig(os.path.join(FIGDIR, "fig8_demo.png"), bbox_inches="tight")
    plt.close(fig)
    print(f"[demo] TSP L={sol_t.cycle_cost:.1f} | GTSP L={sol_g.cycle_cost:.1f} "
          f"(saving {(1-sol_g.cycle_cost/sol_t.cycle_cost)*100:.1f}%), "
          f"coverage GTSP={sol_g.coverage*100:.2f}%")


def main():
    fig_scaling()
    fig_methods()
    fig_modes()
    fig_swath()
    fig_gap()
    fig_meta()
    fig_cells_holes()
    fig_demo()
    print("figures saved to", FIGDIR)


if __name__ == "__main__":
    main()

