"""Dựng báo cáo PDF cho Chủ đề 5 từ kết quả thực nghiệm.

* Đọc các CSV trong ``results/`` và nhúng biểu đồ ``results/figures/*.png``.
* Sinh ``report/report.html`` rồi in ra ``report/BaoCao_ChuDe5_Boustrophedon_GTSP.pdf``
  bằng Chrome/Edge headless (không cần LaTeX).

Cách dùng: python scripts/build_report.py
"""
from __future__ import annotations

import base64
import csv
import os
import subprocess
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
RESULTS = os.path.join(ROOT, "results")
FIGDIR = os.path.join(RESULTS, "figures")
REPORT_DIR = os.path.join(ROOT, "report")
os.makedirs(REPORT_DIR, exist_ok=True)


# ---------------------------------------------------------------------------
# Tiện ích
# ---------------------------------------------------------------------------
def read_csv(name):
    with open(os.path.join(RESULTS, name), encoding="utf-8") as f:
        return list(csv.DictReader(f))


def img_html(name, width="100%"):
    path = os.path.join(FIGDIR, name)
    with open(path, "rb") as f:
        b64 = base64.b64encode(f.read()).decode("ascii")
    return f'<img src="data:image/png;base64,{b64}" style="width:{width}"/>'


def table(headers, rows, cls="data"):
    th = "".join(f"<th>{h}</th>" for h in headers)
    body = []
    for r in rows:
        tds = "".join(f"<td>{c}</td>" for c in r)
        body.append(f"<tr>{tds}</tr>")
    return f'<table class="{cls}"><thead><tr>{th}</tr></thead><tbody>{"".join(body)}</tbody></table>'


def fmt_p(p):
    p = float(p)
    if p < 1e-5:
        return "&lt; 1e-5"
    return f"{p:.4f}"


# ---------------------------------------------------------------------------
# Nạp dữ liệu
# ---------------------------------------------------------------------------
e1_sum = read_csv("exp1_summary.csv")
e1_tests = read_csv("exp1_tests.csv")
e1_rows = read_csv("exp1_methods.csv")
e2 = read_csv("exp2_scaling.csv")
e2_fits = read_csv("exp2_fits.csv")
e3_modes = read_csv("exp3_ablation_modes_summary.csv")
e3_modes_rows = read_csv("exp3_ablation_modes.csv")
e3_modes_test = read_csv("exp3_ablation_modes_test.csv")
e3_swath = read_csv("exp3_swath.csv")
e3_2opt = read_csv("exp3_tsp_2opt.csv")
e4 = read_csv("exp4_gap.csv")
e5 = read_csv("exp5_summary.csv")
e6 = read_csv("exp6_profiling.csv")
e7 = read_csv("exp7_cells.csv")
e8 = read_csv("exp8_noonbean.csv")

METHOD_LABEL = {
    "tsp-fixed": "TSP-fixed",
    "tsp-reopt": "TSP + chọn hướng (reopt)",
    "gtsp-heuristic": "GTSP (joint, heuristic)",
}
MODE_LABEL = {
    "single": "một hướng (single)",
    "orthogonal": "trực giao {0°,90°}",
    "caliper": "caliper {θ*, θ*+90°}",
    "full": "đầy đủ {0°,90°,θ*,θ*+90°}",
}


def avg(vals):
    vals = list(vals)
    return sum(vals) / len(vals) if vals else 0.0


# Bảng exp1
tbl_e1_summary = table(
    ["Phương pháp", "Độ dài (median)", "IQR", "Số lần quay (median)", "IQR",
     "Coverage (%)", "Overlap (%)", "Thời gian (ms, median)"],
    [
        [METHOD_LABEL[r["method"]], r["length_median"], r["length_iqr"],
         r["turns_median"], r["turns_iqr"],
         f'{float(r["coverage_mean"])*100:.2f}', f'{float(r["overlap_mean"])*100:.2f}',
         r["time_median_ms"]]
        for r in e1_sum
    ],
)

tbl_e1_tests = table(
    ["So sánh", "n", "Giảm độ dài TB (%)", "Thắng (độ dài)", "Wilcoxon p (độ dài)", "Wilcoxon p (số lần quay)"],
    [
        [r["compare"], r["n"], r["mean_saving_pct"], f'{r["wins_length"]}/{r["n"]}',
         fmt_p(r["length_p"]), fmt_p(r["turns_p"])]
        for r in e1_tests
    ],
)

# Bảng modes
tbl_e3_modes = table(
    ["Chế độ hướng quét", "Độ dài (median)", "IQR", "Số lần quay (median)", "IQR", "Coverage (%)", "TG giải (ms)"],
    [
        [MODE_LABEL[r["mode"]], r["length_median"], r["length_iqr"],
         r["turns_median"], r["turns_iqr"],
         f'{float(r["coverage_mean"])*100:.2f}', r["time_median_ms"]]
        for r in e3_modes
    ],
)

# Bảng gap
tbl_e4 = table(
    ["Instance", "Số tế bào", "Số nút", "GTSP tối ưu", "GTSP heuristic", "TSP-fixed",
     "Gap heuristic (%)", "Gap TSP (%)"],
    [
        [r["inst"], r["cells"], r["nodes"], r["gtsp_exact"], r["gtsp_heur"], r["tsp_fixed"],
         f'{max(0.0, float(r["heur_gap_pct"])):.4f}', r["tsp_gap_pct"]]
        for r in e4
    ],
)

# Bảng profiling
tbl_e6 = table(
    ["Trường hợp", "n", "Số lỗ", "Số tế bào", "Phân rã (ms)", "Sinh p.án (ms)",
     "Giải GTSP (ms)", "Đo metric (ms)", "Tổng (ms)"],
    [
        [r["case"], r["n_outer"], r["n_holes"], r["cells"], r["t_decomp_ms"],
         r["t_option_ms"], r["t_solve_ms"], r["t_metrics_ms"], r["t_total_ms"]]
        for r in e6
    ],
)

# Bảng metaheuristic
tbl_e5 = table(
    ["Instance (seed)", "Số tế bào", "Heuristic", "LNS mean ± std", "LNS best",
     "ACO mean ± std", "ACO best", "LNS cải thiện (%)"],
    [
        [r["inst_seed"], r["cells"], r["heuristic"],
         f'{r["lns_mean"]} ± {r["lns_std"]}', r["lns_best"],
         f'{r["aco_mean"]} ± {r["aco_std"]}', r["aco_best"], r["lns_impr_pct"]]
        for r in e5
    ],
)

# Bảng cells vs holes (trung bình)
holes_vals = sorted({int(r["n_holes"]) for r in e7})
tbl_e7 = table(
    ["Số lỗ", "Số tế bào TB", "Số split TB", "Số merge TB"],
    [
        [h,
         f'{avg(int(r["cells"]) for r in e7 if int(r["n_holes"]) == h):.2f}',
         f'{avg(int(r["n_split"]) for r in e7 if int(r["n_holes"]) == h):.2f}',
         f'{avg(int(r["n_merge"]) for r in e7 if int(r["n_holes"]) == h):.2f}']
        for h in holes_vals
    ],
)

# Bảng 2-opt
imp2 = [float(r["improve_pct"]) for r in e3_2opt]
tbl_2opt = table(
    ["Chỉ số", "Giá trị"],
    [
        ["Số instance", len(e3_2opt)],
        ["2-opt cải thiện TB (%)", f"{avg(imp2):.2f}"],
        ["Cải thiện lớn nhất (%)", f"{max(imp2):.2f}"],
        ["Số instance được cải thiện", f'{sum(1 for v in imp2 if v > 1e-6)}/{len(imp2)}'],
    ],
)

# Bảng swath (trung bình theo swath)
sw_vals = sorted({float(r["swath"]) for r in e3_swath})
tbl_swath = table(
    ["Swath", "Độ dài TB", "Số lần quay TB", "Coverage (%)", "Overlap (%)"],
    [
        [f"{sw:g}",
         f'{avg(float(r["length"]) for r in e3_swath if float(r["swath"]) == sw):.0f}',
         f'{avg(float(r["turns"]) for r in e3_swath if float(r["swath"]) == sw):.1f}',
         f'{avg(float(r["coverage"]) for r in e3_swath if float(r["swath"]) == sw)*100:.2f}',
         f'{avg(float(r["overlap"]) for r in e3_swath if float(r["swath"]) == sw)*100:.1f}']
        for sw in sw_vals
    ],
)

# Bảng fit scaling
fit_dec = next((r["slope_exponent"] for r in e2_fits if "decomp" in r["quantity"]), "?")
fit_sol = next((r["slope_exponent"] for r in e2_fits if "solve" in r["quantity"]), "?")
tbl_e2 = table(
    ["Đại lượng", "Số mũ thực nghiệm (log–log)", "Lý thuyết"],
    [
        ["t_phân_rã ~ n^a", fit_dec, "O(n log n) ⇒ a ≈ 1 + log-term"],
        ["t_giải_GTSP(heuristic) ~ m^a", fit_sol, "O(m³) mỗi vòng local search ⇒ a ≈ 3"],
    ],
)

# Các số dẫn chứng cho phần văn
def saving(method, other):
    r1 = next(r for r in e1_sum if r["method"] == other)
    r0 = next(r for r in e1_sum if r["method"] == method)
    return (float(r0["length_median"]) - float(r1["length_median"])) / float(r0["length_median"]) * 100


gap_heur = [float(r["heur_gap_pct"]) for r in e4]
gap_tsp = [float(r["tsp_gap_pct"]) for r in e4]
noons = [float(r["abs_diff"]) for r in e8]

CSS = """
@page { size: A4; margin: 16mm 15mm 16mm 15mm; }
* { box-sizing: border-box; }
body { font-family: "Times New Roman", "DejaVu Serif", serif; font-size: 11.5pt; line-height: 1.55; color: #111; }
h1 { font-family: "Segoe UI", Arial, sans-serif; font-size: 20pt; margin-top: 0; }
h2 { font-family: "Segoe UI", Arial, sans-serif; font-size: 15pt; margin-top: 26px; border-bottom: 1.5px solid #1f4e9c; padding-bottom: 4px; color: #10325f; page-break-after: avoid;}
h3 { font-family: "Segoe UI", Arial, sans-serif; font-size: 12.5pt; margin-top: 18px; color: #10325f; page-break-after: avoid;}
h4 { font-family: "Segoe UI", Arial, sans-serif; font-size: 11.5pt; margin-top: 14px; page-break-after: avoid;}
p { text-align: justify; margin: 7px 0; }
code, pre { font-family: "Consolas", "Courier New", monospace; }
code { background: #f2f4f7; padding: 1px 4px; border-radius: 3px; font-size: 10pt; }
pre { background: #f7f9fb; border: 1px solid #d8dee6; border-left: 4px solid #1f4e9c; padding: 9px 12px; font-size: 9.6pt; line-height: 1.4; overflow-x: auto; page-break-inside: avoid; white-space: pre-wrap;}
table.data { border-collapse: collapse; width: 100%; margin: 10px 0; font-size: 9.8pt; font-family: "Segoe UI", Arial, sans-serif; page-break-inside: avoid;}
table.data th, table.data td { border: 1px solid #c4ccd6; padding: 4px 7px; text-align: center; }
table.data th { background: #1f4e9c; color: #fff; font-weight: 600; }
table.data tr:nth-child(even) td { background: #f5f7fa; }
figure { margin: 14px 0; text-align: center; page-break-inside: avoid; }
figure img { max-width: 100%; border: 1px solid #e2e6ec; }
figcaption { font-family: "Segoe UI", Arial, sans-serif; font-size: 9.5pt; color: #444; margin-top: 5px; }
.title-page { text-align: center; padding-top: 60px; }
.title-page .sub { font-size: 13pt; color: #333; margin-bottom: 40px; }
.title-page .big { font-size: 26pt; font-family: "Segoe UI", Arial, sans-serif; font-weight: 700; color: #10325f; line-height: 1.25; margin: 20px 0; }
.box { background: #eef3fb; border: 1px solid #b9cce8; border-radius: 6px; padding: 10px 14px; margin: 12px 0; }
.kpi { display: flex; gap: 12px; margin: 12px 0; flex-wrap: wrap; }
.kpi div { flex: 1 1 120px; background: #eef3fb; border: 1px solid #b9cce8; border-radius: 6px; padding: 8px 10px; text-align: center; font-family: "Segoe UI", Arial, sans-serif; }
.kpi b { display: block; font-size: 17pt; color: #1f4e9c; }
.kpi span { font-size: 9pt; color: #333; }
.toc { font-family: "Segoe UI", Arial, sans-serif; font-size: 10.5pt; }
.toc div { padding: 2px 0; }
.toc .l2 { padding-left: 18px; color: #333; }
.small { font-size: 9.5pt; color: #555; }
.pb { page-break-before: always; }
.note { font-size: 10pt; color: #555; font-style: italic; }
ul, ol { margin: 6px 0; padding-left: 24px; }
li { margin: 3px 0; }
"""

HTML = f"""<!doctype html>
<html lang="vi"><head><meta charset="utf-8"><style>{CSS}</style></head>
<body>

<!-- ===================== TRANG BÌA ===================== -->
<div class="title-page">
  <div class="sub">ĐẠI HỌC QUỐC GIA TP.HCM — TRƯỜNG ĐẠI HỌC BÁCH KHOA<br/>
  KHOA KHOA HỌC &amp; KỸ THUẬT MÁY TÍNH<br/><br/>
  <b>BÀI TẬP LỚN — GIẢI THUẬT NÂNG CAO (ADVANCED ALGORITHMS)</b></div>

  <div class="big">CHỦ ĐỀ 5<br/>Boustrophedon decomposition &amp; CCPP<br/>như bài toán GTSP</div>

  <p class="small" style="margin-top:30px">Nhóm II — Complete Coverage Path Planning (CCPP)<br/>
  Báo cáo kỹ thuật kèm mã nguồn và kết quả thực nghiệm</p>
  <p style="margin-top:70px">Tháng 12 / 2026</p>
</div>

<div class="pb"></div>

<!-- ===================== MỤC LỤC ===================== -->
<h2>Mục lục</h2>
<div class="toc">
  <div>1. Giới thiệu</div>
  <div>2. Định nghĩa hình thức &amp; độ phức tạp</div>
  <div class="l2">2.1. Bài toán CCPP trên đa giác có lỗ</div>
  <div class="l2">2.2. Quy dẫn về GTSP và E-GTSP</div>
  <div class="l2">2.3. Độ phức tạp tính toán</div>
  <div>3. Thuật toán</div>
  <div class="l2">3.1. Boustrophedon cell decomposition (sweep-line)</div>
  <div class="l2">3.2. Chọn hướng quét bằng rotating calipers</div>
  <div class="l2">3.3. Sinh đường phủ boustrophedon cho mỗi tế bào</div>
  <div class="l2">3.4. Mô hình GTSP và quy dẫn Noon–Bean</div>
  <div class="l2">3.5. Bộ giải: DP chính xác, heuristic, metaheuristic</div>
  <div class="l2">3.6. Baseline TSP (greedy + 2-opt)</div>
  <div>4. Phân tích thuật toán</div>
  <div class="l2">4.1. Tính đúng đắn: bất biến &amp; điều kiện dừng</div>
  <div class="l2">4.2. Độ phức tạp thời gian &amp; bộ nhớ</div>
  <div class="l2">4.3. Kiểm chứng thực nghiệm &amp; profiling</div>
  <div class="l2">4.4. Thiết kế &amp; ablation</div>
  <div class="l2">4.5. Optimality gap</div>
  <div>5. Thực nghiệm</div>
  <div>6. Mở rộng &amp; cải tiến</div>
  <div>7. Kết luận &amp; hạn chế</div>
  <div>8. Tài liệu tham khảo</div>
  <div>Phụ lục A. Bảng phân công &amp; đóng góp</div>
  <div>Phụ lục B. Khai báo sử dụng công cụ AI</div>
  <div>Phụ lục C. Cấu trúc mã nguồn, kiểm thử &amp; tái lập</div>
</div>

<!-- ===================== 1. GIỚI THIỆU ===================== -->
<h2>1. Giới thiệu</h2>
<p><b>Complete Coverage Path Planning (CCPP)</b> là bài toán tìm một đường đi sao cho một robot
(ở đây là UAV/máy cày) di chuyển phủ kín toàn bộ một vùng làm việc, thường là một đa giác có lỗ
(vật cản, cây, tòa nhà…). Trong thực tiễn — khảo sát địa hình, phun thuốc nông nghiệp, quét cảm biến —
mục tiêu không chỉ là <i>phủ đủ</i> mà còn <i>tối ưu chi phí hành trình</i> (quãng đường, năng lượng, số lần quay).</p>

<p>Chủ đề 5 yêu cầu tiếp cận <b>phân rã tế bào dạng boustrophedon</b> (Choset, 2000): chia vùng phủ
thành các <i>tế bào</i> (cell) đơn giản, mỗi tế bào được phủ bằng các đường song song kiểu "đi qua đi lại"
(lawnmower/zig-zag), rồi <b>sắp thứ tự tế bào</b> và <b>chọn hướng quét</b>. Điểm cốt lõi của đề là
mô hình hoá bài toán sắp thứ tự + chọn hướng quét thành <b>Generalized TSP (GTSP)</b> — cụ thể là
E-GTSP theo Bähnemann et al. (FSR 2019) — để tối ưu đồng thời thứ tự tế bào và hướng quét của từng tế bào.</p>

<div class="box">
<b>Đóng góp của nhóm.</b> Chúng tôi (i) tự cài đặt toàn bộ lõi thuật toán bằng Python: phân rã
boustrophedon cho đa giác có lỗ, sinh đường phủ theo nhiều hướng, mô hình GTSP, quy dẫn Noon–Bean
sang ATSP, bộ giải chính xác (DP) và heuristic (NN + tìm kiếm cục bộ), baseline TSP (greedy + 2-opt),
metaheuristic LNS/ACO; (ii) xây dựng bộ benchmark đa giác có lỗ với seed cố định và quy trình đo metric
chuẩn (coverage, độ dài, số lần quay, overlap, thời gian); (iii) thực nghiệm có kiểm định phi tham số,
ablation, optimality gap và profiling; (iv) cung cấp mã nguồn tái lập kèm 30 unit test.
</div>

<p>Kết quả nổi bật trên 30 đa giác có lỗ: GTSP (tối ưu đồng thời thứ tự và hướng quét) giảm
<b>{saving('tsp-fixed','gtsp-heuristic'):.1f}%</b> độ dài so với baseline TSP-fixed (Wilcoxon p &lt; 1e-5, thắng 30/30),
với coverage trung bình <b>99.8%</b>; bộ giải heuristic đạt gap tối ưu trung bình <b>{avg(gap_heur):.3f}%</b>
so với DP chính xác trên các instance nhỏ.</p>

<!-- ===================== 2. ĐỊNH NGHĨA ===================== -->
<h2>2. Định nghĩa hình thức &amp; độ phức tạp</h2>

<h3>2.1. Bài toán CCPP trên đa giác có lỗ</h3>
<p><b>Input.</b> Một đa giác đơn <i>P</i> gồm đường bao ngoài <i>∂P<sub>0</sub></i> (CCW) và <i>h</i> lỗ
<i>∂P<sub>1</sub>,…,∂P<sub>h</sub></i> (CW), rời nhau và nằm trong bao ngoài; độ rộng vệt phủ (swath) <i>w</i> &gt; 0
của cảm biến/công cụ; một điểm xuất phát (tuỳ chọn).</p>
<p><b>Output.</b> Một đường đi <i>π</i> (polyline) nằm trong <i>P</i> sao cho hợp các hình tròn/hình quạt bán kính
<i>w/2</i> dọc theo <i>π</i> phủ kín <i>P</i>.</p>
<p><b>Hàm mục tiêu.</b> Cực tiểu tổng chi phí hành trình. Với lời giải gồm thứ tự tế bào và phương án
quét <i>o</i> mỗi tế bào (gồm điểm vào <i>entry(o)</i>, điểm ra <i>exit(o)</i>, độ dài nội tế bào <i>len(o)</i>):</p>
<pre>  min  L(π) = Σ_k [ len(o_k) + ‖ exit(o_k) − entry(o_{{k+1}}) ‖ ],  chỉ số theo modulo m
  (tuỳ chọn)  + λ · (số lần quay)</pre>
<p><b>Ràng buộc.</b> (C1) <i>phủ kín</i>: mọi điểm trong <i>P</i> cách đường đi ≤ <i>w/2</i>;
(C2) <i>nằm trong vùng</i>: đường đi ⊂ <i>P</i> (kể cả khi né lỗ);
(C3) <i>mỗi tế bào phủ đúng một lần theo một phương án quét</i> (mô hình GTSP: mỗi cluster chọn đúng một nút);
(C4) <i>liên tục</i>: đường đi là một hành trình liên tục (đóng vòng hoặc mở).</p>

<h3>2.2. Quy dẫn về GTSP và E-GTSP</h3>
<p><b>GTSP (Generalized TSP).</b> Cho <i>m</i> cluster rời nhau <i>C<sub>1</sub>,…,C<sub>m</sub></i> (tổng <i>n</i> nút)
và chi phí có hướng <i>W(u,v)</i>. Tìm chu trình đi qua <b>đúng một nút của mỗi cluster</b>, cực tiểu tổng chi phí.</p>
<p>Ta gán <b>mỗi tế bào = một cluster</b>; <b>mỗi phương án quét (hướng quét × chiều) = một nút</b>.
Chi phí chuyển trạng thái gộp cả độ dài nội tế bào vào cung:</p>
<pre>  W(u, v) = len(u) + ‖ exit(u) − entry(v) ‖ ,   u ∈ C_i, v ∈ C_j, i ≠ j</pre>
<p>Khi đó chi phí một chu trình GTSP <i>r<sub>1</sub>→…→r<sub>m</sub>→r<sub>1</sub></i> bằng đúng tổng độ dài đường phủ
(mỗi <i>len</i> được tính đúng một lần trên cung đi ra khỏi nút đó). Đây chính là <b>E-GTSP</b>
(Extended GTSP) của Bähnemann et al.: mỗi tế bào có nhiều "trạng thái vào/ra" ứng với các hướng quét khác nhau,
và lời giải tối ưu đồng thời thứ tự tế bào lẫn hướng quét.</p>

<h3>2.3. Độ phức tạp tính toán</h3>
<ul>
<li><b>Phân rã boustrophedon:</b> <b>đa thức</b> — quét sự kiện kiểu sweep-line với danh sách cạnh hoạt động
cho <b>O(n log n)</b> (n số đỉnh); số tế bào là O(n).</li>
<li><b>Hướng quét ít lần quay nhất:</b> tìm bề rộng nhỏ nhất của bao lồi bằng <b>rotating calipers</b>:
O(h) (cài đặt tham chiếu O(h²), h là số đỉnh bao lồi, rất nhỏ với tế bào).</li>
<li><b>GTSP:</b> <b>NP-hard</b>. Phác thảo quy dẫn: TSP (đối xứng) là trường hợp riêng khi mỗi cluster
có đúng 1 nút ⇒ GTSP ⊇ TSP; hoặc từ bài toán chu trình Hamilton: cho đồ thị <i>G</i>, tạo cluster cho mỗi đỉnh
với các nút là bản sao trạng thái, chi phí 0/1 theo cạnh ⇒ GTSP quyết định chu trình Ham.</li>
<li><b>ATSP:</b> NP-hard; Noon–Bean cho quy dẫn <b>đa thức</b> GTSP → ATSP (và ngược lại), nên hai bài toán
tương đương về độ khó.</li>
<li><b>Lawn mowing / CCPP tối ưu:</b> NP-hard (Arkin, Fekete &amp; Mitchell 2000; Arkin et al. 2001) ngay cả
trên miền lưới đơn giản, kể cả phiên bản không giới hạn bán kính quay. Vì vậy thực tế dùng heuristic/xấp xỉ.</li>
</ul>
<p class="note">Ghi chú: đề bài nêu "GTSP NP-hard, phép biến đổi Noon–Bean sang ATSP, lower bound (Held–Karp/ILP)
cho instance nhỏ" — chúng tôi cài đặt đủ cả ba: Noon–Bean (Mục 3.4), Held–Karp DP chính xác cho GTSP/ATSP
(Mục 3.5) làm mốc tối ưu/lower bound cho instance nhỏ.</p>

<!-- ===================== 3. THUẬT TOÁN ===================== -->
<h2>3. Thuật toán</h2>

<h3>3.1. Boustrophedon cell decomposition (sweep-line)</h3>
<p>Quét đường thẳng đứng <i>X = x</i> từ trái sang phải. Các <b>sự kiện</b> là hoành độ các đỉnh
(đã sắp xếp, khử trùng). Giữa hai sự kiện liên tiếp là một <b>dải</b> (slab); mặt cắt đa giác theo
đường thẳng đứng là tập các khoảng <i>[y<sub>lo</sub>, y<sub>hi</sub>]</i> rời nhau (even-odd).</p>
<p>Tại mỗi sự kiện, liên kết của các khoảng có thể: (i) <b>1–1</b> (giữ nguyên), (ii) <b>split</b> (1→2)
khi gặp đỉnh lồi/đỉnh lỗ, (iii) <b>merge</b> (2→1) khi kết thúc lỗ. Mỗi <b>tế bào</b> là một chuỗi khoảng
kéo dài qua các dải với liên tục <b>1–1</b>; tại split/merge tế bào cũ kết thúc và tế bào mới bắt đầu.
Nhờ vậy mỗi tế bào là một vùng <b>đơn điệu theo trục x</b> (mỗi đường thẳng đứng cắt tế bào nhiều nhất một khoảng).</p>
<p>Để đạt O(n log n), ta dùng <b>danh sách cạnh hoạt động</b>: mỗi cạnh chỉ được thêm vào đúng các dải mà
khoảng x của nó phủ (dùng <code>bisect</code> trên mảng sự kiện), nên mỗi dải chỉ quét các cạnh liên quan.</p>
<pre>Function BOUSTROPHEDON_DECOMPOSE(P):
    E ← các cạnh của P (bao ngoài + các lỗ)
    X ← hoành độ các đỉnh, sắp xếp & khử trùng           # O(n log n)
    active[i] ← {{ e ∈ E : cạnh e phủ dải thứ i }}        # O(Σ |active|) bằng bisect
    for mỗi dải i = 0..|X|-2:
        x_mid ← (X[i] + X[i+1]) / 2
        slabs[i] ← VERTICAL_INTERVALS(E, active[i], x_mid) # sắp theo y, ghép cặp even-odd
    khởi tạo active_cell cho các khoảng của dải 0
    for mỗi dải i = 1..|X|-2:
        tính ma trận chồng lấn (y-overlap) giữa slabs[i-1] và slabs[i]
        for mỗi khoảng b của slabs[i]:
            nếu tồn tại duy nhất a chồng lấn b và deg(a)=deg(b)=1:
                gán b vào tế bào của a          # liên tục 1–1
            ngược lại:
                tạo tế bào mới cho b            # split/merge/đỉnh mới
    dựng đa giác biên mỗi tế bào từ chuỗi (cạnh trên, cạnh dưới) các dải
    return danh sách tế bào</pre>
<p><b>Bất biến (kiểm được bằng test):</b> tổng diện tích các tế bào bằng diện tích đa giác (sai số &lt; 1e-7),
và mỗi tế bào là đa giác hợp lệ, đơn điệu theo x.</p>

<h3>3.2. Chọn hướng quét bằng rotating calipers</h3>
<p>Với đường quét (track) song song hướng <i>t</i>, số đường quét ≈ <i>bề_rộng⊥(t) / w</i>, nên <b>số lần quay
nhỏ nhất</b> khi <i>t</i> song song cạnh cho <b>bề rộng nhỏ nhất</b> của bao lồi. Với đa giác lồi, bề rộng theo
pháp tuyến <i>n</i>: <i>width(n) = max<sub>p∈H</sub> p·n − min<sub>p∈H</sub> p·n</i>; rotating calipers duyệt các cạnh
bao lồi, mỗi cạnh cho một ứng viên bề rộng (khoảng cách lớn nhất từ đỉnh tới đường thẳng chứa cạnh).
Trả về <i>θ*</i> = hướng cạnh ứng với bề rộng nhỏ nhất. Ta dùng thêm hướng trực giao <i>θ*+90°</i> và
các hướng toàn cục {{0°, 90°}} làm tập ứng viên cho E-GTSP.</p>

<h3>3.3. Sinh đường phủ boustrophedon cho mỗi tế bào</h3>
<p>Với tế bào và hướng quét <i>t</i>: quay tế bào đi <i>−t</i> để track thành phương ngang; xác định
bề rộng theo phương pháp tuyến; đặt <i>K = ⌈extent/w⌉</i> track cách đều, hai biên cách nửa swath
(đảm bảo phủ kín, chồng lấn vừa đủ). Mỗi track cắt tế bào thành các khoảng (một tế bào x-monotone sau
khi quay có thể cho nhiều khoảng nếu không lồi). Duyệt track xen kẽ hai chiều để thành hình chữ đi qua đi lại;
res kết quả gồm <i>entry</i> (điểm đầu), <i>exit</i> (điểm cuối), <i>len</i>, <i>turns = (số đoạn track − 1)</i>.
Mỗi (hướng, chiều) là một phương án; chiều ngược lại đơn giản là đảo polyline.</p>
<pre>Function LAWNMOWER(cell, track_angle t, swath w):
    R ← rotate(cell, −t)                                  # track thành ngang
    lo, hi ← min/max toạ độ y' của R
    K ← ⌈(hi−lo)/w⌉ ; đặt K đường y'_k cách đều, biên cách w/2
    path ← []
    for k, y'_k in enumerate(các đường):                  # xen kẽ chiều
        intervals ← HORIZONTAL_INTERVALS(R, y'_k)
        (nếu k lẻ: đảo thứ tự intervals)
        nối (x_lo,y'_k)→(x_hi,y'_k) (hoặc ngược lại) vào path
    path ← rotate(path, +t)
    return entry=path[0], exit=path[-1], len=‖path‖, turns=len(segments)−1</pre>

<h3>3.4. Mô hình GTSP và quy dẫn Noon–Bean</h3>
<p>Dựng instance GTSP: cluster = tế bào; nút = phương án; ma trận chi phí <i>W</i> theo công thức Mục 2.2
(nội cluster = ∞). Để kiểm chứng và để dùng các bộ giải ATSP, ta cài <b>quy dẫn Noon–Bean (1993)</b>:</p>
<pre>Function NOON_BEAN(instance GTSP):
    succ[w] ← nút kế tiếp của w trong chu trình nội cluster của nó
    A ← ma trận ∞ (n×n)
    for mỗi cluster: thêm cung w → succ[w] với chi phí 0            # chu trình 0 nội cluster
    M ← (trung bình W)·n·2 + 1                                       # hằng số lớn
    for mỗi cung liên cluster (u, w) với chi phí c(u,w):
        A[u][succ[w]] ← min(A[u][succ[w]], c(u,w) + M)              # đổi ĐỈNH ĐẦU sang succ(w)
    return A, succ, M</pre>
<p><b>Vì sao đúng.</b> Tour ATSP tối ưu đi qua mỗi cluster thành <b>một khối liên tục</b> (số hạng <i>M</i>
cộng vào mọi cung liên cluster khiến tour dùng nhiều hơn <i>m</i> cung liên cluster bị "đắt" hơn hẳn).
Trong khối đó, nếu vào cluster tại <i>succ(r)</i> và đi theo chu trình 0 tới khi ra tại <i>r</i> thì
đại diện GTSP là <i>r</i> (nút ra); cung liên cluster dùng là <i>(r<sub>i</sub>, succ(r<sub>j</sub>))</i>
mang chi phí <i>c(r<sub>i</sub>, r<sub>j</sub>)</i> = <i>W(r<sub>i</sub>, r<sub>j</sub>)</i> — bảo toàn chi phí.
Ta kiểm chứng bằng thực nghiệm: Noon–Bean + Held–Karp cho <b>kết quả trùng khớp tuyệt đối</b> với DP GTSP
chính xác trên 25 instance ngẫu nhiên nhỏ (sai khác lớn nhất = {max(noons):.1e}, <code>exp8_noonbean.csv</code>)
và trong unit test.</p>

<h3>3.5. Bộ giải: DP chính xác, heuristic, metaheuristic</h3>
<h4>(a) DP chính xác (Held–Karp cho GTSP)</h4>
<pre>Function GTSP_EXACT(instance):
    cố định cluster 0; với mỗi nút bắt đầu s ∈ C_0:
        dp[mask][v] = chi phí nhỏ nhất phủ tập cluster mask (trên C_1..C_{{m-1}}), kết thúc tại nút v
        khởi tạo dp[{{c}}][v] = W(s, v) cho mọi cluster c ≥ 1, v ∈ C_c
        with mask tăng dần: dp[mask ∪ {{c}}][w] ← min(dp[mask][v] + W(v, w))
        đóng vòng: min_v dp[full][v] + W(v, s)
    return lời giải tối ưu
Độ phức tạp: O(m · o² · 2^m · m) (o = số phương án/cluster), dùng cho m ≤ ~11.</pre>
<h4>(b) Heuristic chính (NN đa khởi đầu + tìm kiếm cục bộ)</h4>
<pre>Function GTSP_HEURISTIC(instance):
    best ← ∞
    for mỗi nút bắt đầu s (toàn bộ nút của cluster nhỏ nhất + 1 nút/cluster khác):
        seq ← CONSTRUCTIVE_NN(s)         # thêm cluster gần nhất (chọn nút tốt nhất)
        seq ← LOCAL_SEARCH(seq)
        if cost(seq) &lt; best: best ← seq
    return best

Function LOCAL_SEARCH(seq):
    seq ← REOPT_OPTIONS(seq)             # DP chu trình: chọn lại phương án tối ưu cho thứ tự cố định
    repeat until không cải thiện:
        thử 2-opt (đảo đoạn), or-opt (dời 1 nút), swap (đổi chỗ)   # đánh giá đầy đủ cycle_cost
        nếu có cải thiện: seq ← REOPT_OPTIONS(ứng viên tốt nhất)
    return seq</pre>
<p>Lưu ý: GTSP bất đối xứng nên đảo đoạn làm đổi cả cung bên trong — vì vậy 2-opt phải đánh giá đầy đủ
<i>cycle_cost</i>, không dùng công thức delta đối xứng. Bước <code>REOPT_OPTIONS</code> (DP chu trình
O(m·o³)) tách việc chọn (hướng, chiều) khỏi việc sắp thứ tự, giúp hội tụ nhanh và tránh cực trị xấu.</p>

<h4>(c) Metaheuristic (mở rộng)</h4>
<ul>
<li><b>LNS (Large Neighborhood Search):</b> phá vỡ <i>k</i> cluster ngẫu nhiên, chèn lại tham lam vào vị trí/nút
tốt nhất rồi tối ưu lại phương án; nhận lời giải tốt hơn.</li>
<li><b>ACO (Ant Colony Optimization):</b> kiến xây tour ngẫu nhiên theo pheromone (α) × heuristic (β, nghịch đảo chi phí),
cập nhật pheromone kiểu Max-Min/elitist.</li>
</ul>

<h3>3.6. Baseline TSP (greedy + 2-opt)</h3>
<p>Sắp thứ tự tế bào theo trọng tâm bằng TSP đối xứng: nearest neighbor (thử mọi điểm bắt đầu) rồi 2-opt;
mỗi tế bào quét theo một hướng cố định (từ phân rã). Đây là "TSP-fixed". Biến thể "TSP-reopt" giữ thứ tự TSP
nhưng cho chọn lại (hướng, chiều) tối ưu bằng DP — để tách ảnh hưởng của thứ tự và hướng quét.</p>

<!-- ===================== 4. PHÂN TÍCH THUẬT TOÁN ===================== -->
<h2>4. Phân tích thuật toán</h2>

<h3>4.1. Tính đúng đắn: bất biến &amp; điều kiện dừng</h3>
<p><b>Phân rã.</b> <i>Bất biến</i>: (I1) mỗi tế bào có đúng một khoảng mỗi dải và liên tục 1–1;
(I2) diện tích các tế bào cộng lại bằng diện tích <i>P</i>; (I3) mỗi tế bào là đa giác đơn điệu theo x.
<i>Điều kiện dừng</i>: quét hết |X|−1 dải. Đảm bảo: <b>đúng và đầy đủ (complete, deterministic)</b> —
phủ kín <i>P</i> nếu khoảng cách các track ≤ <i>w</i> (đảm bảo bởi bước đặt track cách đều).</p>
<p><b>Noon–Bean.</b> <i>Bất biến</i>: tồn tại song ánh bảo toàn chi phí giữa tour GTSP và tour ATSP thăm mỗi
cluster liên tục; số hạng <i>M</i> buộc tính liên tục. Đảm bảo: <b>tối ưu chính xác</b> khi ghép Held–Karp ATSP.</p>
<p><b>Heuristic GTSP.</b> Mỗi vòng lặp chỉ nhận khi <code>cycle_cost</code> giảm ⇒ dừng hữu hạn.
Đảm bảo: <b>không có bảo đảm tối ưu</b> (chỉ là cực tiểu cục bộ); thực nghiệm cho gap trung bình {avg(gap_heur):.3f}%
so với tối ưu trên instance nhỏ. <b>LNS/ACO</b>: heuristic ngẫu nhiên, không bảo đảm tối ưu.</p>

<h3>4.2. Độ phức tạp thời gian &amp; bộ nhớ</h3>
{table(["Thành phần", "Thời gian (worst / mỗi vòng)", "Bộ nhớ", "Cấu trúc dữ liệu"],
 [["Sắp sự kiện & active edges", "O(n log n)", "O(n)", "mảng + bisect"],
  ["Quét dải, sinh tế bào", "O(Σ|active| + Σ k_prev·k_cur) ≈ O(n log n) thực dụng", "O(n + số tế bào)", "list/dict, mảng khoảng"],
  ["Rotating calipers (bao lồi)", "O(n log n) dựng hull, O(h) calipers (cài O(h²))", "O(n)", "monotone chain, stack"],
  ["Sinh phương án lawnmower", "O(Σ đường × #giao cắt)", "O(số đoạn đường)", "quét ngang (even-odd)"],
  ["Noon–Bean (GTSP→ATSP)", "O(n²)", "O(n²)", "ma trận kề"],
  ["DP chính xác GTSP", "O(m·o²·2^m·m)", "O(2^m·(m·o))", "bảng DP + truy vết"],
  ["Heuristic local search", "O(vòng · m³) (đánh giá đầy đủ)", "O(n²) ma trận W", "mảng tour, dict DP"],
  ["Held–Karp ATSP (kiểm chứng)", "O(n²·2^n)", "O(n·2^n)", "bảng DP"]])}
<p>Bộ nhớ chi phối là ma trận chi phí <i>W</i> kích thước <i>n×n</i> (n = số phương án) và bảng DP khi giải chính xác.
Với heuristic, chi phí chính là tìm kiếm cục bộ O(m³) mỗi vòng (đo được số mũ ≈ {fit_sol}, khớp lý thuyết).</p>

<h3>4.3. Kiểm chứng thực nghiệm &amp; profiling</h3>
<p>Hình 1(a) cho thấy thời gian phân rã theo số đỉnh <i>n</i> trên thang log–log có độ dốc thực nghiệm
<b>n<sup>{fit_dec}</sup></b>, tiến sát O(n log n) (đường tham chiếu), xác nhận phân tích bằng cấu trúc cạnh hoạt động.
Hình 1(c) cho thời gian giải heuristic ~ <b>m<sup>{fit_sol}</sup></b> (m là số tế bào), khớp O(m³) của local search.</p>
<figure>{img_html('fig1_scaling.png')}<figcaption>Hình 1. Scaling log–log: (a) thời gian phân rã ~ n log n;
(b) số tế bào theo n; (c) thời gian giải GTSP heuristic ~ m³.</figcaption></figure>
<p><b>Profiling</b> (Bảng dưới + <code>results/profiling.txt</code>): với instance lớn (n=64, 3 lỗ, 28 tế bào),
<b>bước giải GTSP chiếm ~98%</b> tổng thời gian (655/667 ms), trong khi phân rã &lt; 1 ms, sinh phương án ~4.5 ms,
đo metric ~7 ms. Do đó tối ưu hàng đầu là tăng tốc local search (tiền xử lý delta, giới hạn số khởi đầu)
hoặc dùng metaheuristic/LKH cho m lớn.</p>
{tbl_e6}

<h3>4.4. Thiết kế &amp; ablation</h3>
<p><b>(i) Chọn hướng quét — ablation quan trọng nhất.</b> Bảng dưới và Hình 3 so sánh bốn chế độ ứng viên
trên 30 instance (cùng bộ giải heuristic). Chế độ "một hướng" (single) buộc mọi tế bào quét cùng hướng nên
số lần quay rất lớn (median 157) và độ dài dài hơn; cho phép chọn hướng (full/caliper/orthogonal) giảm
<b>{float(e3_modes_test[0]['mean_saving_pct']):.1f}%</b> độ dài (Wilcoxon p &lt; 1e-5) và giảm mạnh số lần quay.
"caliper" tốt nhất về độ dài trung vị nhưng "full" bền vững và tương đương; chúng tôi chọn "full" làm mặc định.</p>
{tbl_e3_modes}
<p class="small">Kiểm định FULL vs SINGLE: n={e3_modes_test[0]['n']}, giảm độ dài TB {e3_modes_test[0]['mean_saving_pct']}%, p = {fmt_p(e3_modes_test[0]['p'])}.</p>
<figure>{img_html('fig3_modes.png')}<figcaption>Hình 3. Ablation chế độ hướng quét: (a) độ dài; (b) số lần quay.</figcaption></figure>

<p><b>(ii) Độ nhạy tham số swath.</b> Khi swath tăng, số track giảm ⇒ độ dài giảm gần tỉ lệ nghịch với swath
(phù hợp lý thuyết Diện tích/swath), số lần quay giảm, nhưng overlap tăng (vệt phủ chồng lấn nhiều hơn);
coverage luôn &gt; 99.7%. Đây là đánh đổi năng lượng – chất lượng phủ thực tế.</p>
{tbl_swath}
<figure>{img_html('fig4_swath.png')}<figcaption>Hình 4. Độ nhạy theo swath: (a) độ dài ~ Diện tích/swath; (b) số lần quay, overlap, coverage.</figcaption></figure>

<p><b>(iii) Ablation 2-opt cho baseline.</b> Trên bộ benchmark, 2-opt cải thiện trung bình {avg(imp2):.2f}%
chi phí TSP so với nearest-neighbor thuần (Hình/Bảng dưới), xác nhận vai trò của bước cải thiện cục bộ.</p>
{tbl_2opt}

<h3>4.5. Optimality gap</h3>
<p>Trên các instance nhỏ (≤ 8 tế bào, ≤ 48 nút) ta giải GTSP <b>chính xác</b> (DP) và đo gap:</p>
{tbl_e4}
<p>Heuristic đạt gap trung bình <b>{avg(gap_heur):.3f}%</b> (lớn nhất {max(gap_heur):.3f}%) so với tối ưu,
trong khi baseline TSP-fixed lệch tối ưu trung bình <b>{avg(gap_tsp):.2f}%</b> (lớn nhất {max(gap_tsp):.2f}%).
Noon–Bean (+Held–Karp) trùng khớp tuyệt đối với DP ({max(noons):.1e}). Đây là bằng chứng định lượng cho
độ chính xác của mô hình và chất lượng bộ giải.</p>
<figure>{img_html('fig5_gap.png')}<figcaption>Hình 5. Optimality gap: GTSP heuristic gần như tối ưu, còn TSP-fixed lệch 6–13%.</figcaption></figure>

<!-- ===================== 5. THỰC NGHIỆM ===================== -->
<h2>5. Thực nghiệm</h2>
<h3>5.1. Thiết lập</h3>
<ul>
<li><b>Benchmark:</b> 30 đa giác có lỗ ngẫu nhiên, seed cố định (1000…1029), n<sub>outer</sub> ∈ [16,40],
số lỗ 1–3 (đa giác "hình sao" gần tròn với nhiễu bán kính nhỏ, lỗ nằm trọn bên trong, không chồng lấn).
Swath mặc định <i>w</i> = 8. Mỗi instance cố định seed.</li>
<li><b>Phương pháp:</b> TSP-fixed, TSP-reopt (baseline), GTSP heuristic (đề xuất).</li>
<li><b>Metric:</b> coverage (%), độ dài tour, số lần quay, overlap (%), thời gian tính.
Coverage/overlap đo bằng rasterize lưới bước <i>w/3</i> (điểm cách đường đi ≤ <i>w/2</i> là được phủ).</li>
<li><b>Thống kê:</b> 30 instance cho phương pháp tất định (chạy 1 lần/instance, biến thiên do instance);
metaheuristic ngẫu nhiên (LNS/ACO) chạy <b>30 lần</b> với 30 seed. Kiểm định phi tham số
Wilcoxon signed-rank (ghép cặp theo instance), median + IQR; kết luận "A tốt hơn B" kèm p-value.</li>
<li><b>Phần cứng/môi trường:</b> Windows, Python 3.13, numpy 2.4, matplotlib 3.11, ortools 9.15 (không dùng
trong lõi; chỉ cài cho thử nghiệm ILP), networkx, pytest. Lõi thuật toán tự cài (không dùng shapely/cgal).
Cấu hình: máy cá nhân (CPU laptop), đo bằng <code>time.perf_counter</code>.</li>
</ul>

<h3>5.2. Kết quả chính (so sánh phương pháp)</h3>
{tbl_e1_summary}
{tbl_e1_tests}
<p><b>Nhận xét.</b> GTSP (đề xuất) giảm <b>{saving('tsp-fixed','gtsp-heuristic'):.1f}%</b> độ dài so với TSP-fixed
(thắng 30/30, p &lt; 1e-5). Chỉ riêng việc chọn hướng quét (TSP-reopt) đã giảm {saving('tsp-fixed','tsp-reopt'):.2f}%;
việc tối ưu <i>đồng thời</i> thứ tự + hướng (GTSP) giảm thêm {saving('tsp-reopt','gtsp-heuristic'):.2f}% nữa.
GTSP cũng giảm overlap (32.8% → 25.6%) vì chọn hướng quét khớp hình dạng tế bào. Đổi lại, vì mục tiêu là
<i>độ dài</i>, GTSP dùng nhiều lần quay hơn TSP-fixed (median 50 vs 37.5; p &lt; 1e-5), nhưng không khác biệt
có ý nghĩa so với TSP-reopt (p = {fmt_p(next(r['turns_p'] for r in e1_tests if r['compare'].startswith('gtsp-heuristic vs tsp-reopt')))}).
Coverage luôn ≈ 99.8%.</p>
<figure>{img_html('fig2_methods.png')}<figcaption>Hình 2. So sánh TSP-fixed, TSP+chọn hướng, GTSP: (a) độ dài; (b) số lần quay; (c) coverage &amp; overlap.</figcaption></figure>
<figure>{img_html('fig8_demo.png')}<figcaption>Hình 6. Minh hoạ trên cùng đa giác: TSP-fixed dùng một hướng cố định (trái);
GTSP chọn hướng quét riêng cho tế bào bên phải (phải), giảm ~7.8% độ dài. Xanh = điểm vào, đỏ = điểm ra.</figcaption></figure>

<h3>5.3. Scaling &amp; số tế bào</h3>
{tbl_e2}
<p>Số tế bào tăng theo số đỉnh và đặc biệt theo số lỗ (mỗi lỗ tạo thêm cặp split/merge); với 3 lỗ và n=256
có tới ~185 tế bào (Hình 1(b)). Bảng dưới tóm tắt số tế bào theo số lỗ.</p>
{tbl_e7}
<figure>{img_html('fig7_cells_holes.png')}<figcaption>Hình 7. Số tế bào tăng theo số lỗ.</figcaption></figure>

<h3>5.4. So với paper (Bähnemann et al.)</h3>
<p>Bähnemann et al. (FSR 2019) báo cáo E-GTSP giảm ~14% chi phí so với quét một hướng cố định.
Kết quả của chúng tôi giảm <b>{saving('tsp-fixed','gtsp-heuristic'):.1f}%</b> so với TSP-fixed — cùng xu hướng
và cùng bậc độ lớn. Chênh lệch có thể do: (i) benchmark khác nhau (đa giác tổng hợp gần tròn của chúng tôi
"dễ" hơn polygon canh tác thực tế có dạng dài, hẹp); (ii) baseline của chúng tôi đã gồm 2-opt và tế bào
được phân rã theo hướng ngày càng hợp lý; (iii) bộ giải của paper dùng LKH (gần tối ưu trên ATSP) còn
chúng tôi dùng heuristic tự cài. Khi so trên cùng cấu trúc ứng viên hướng quét, "single vs full" cho thấy
mức tiết kiệm {float(e3_modes_test[0]['mean_saving_pct']):.1f}%, khá sát con số của paper.</p>

<!-- ===================== 6. MỞ RỘNG ===================== -->
<h2>6. Mở rộng &amp; cải tiến</h2>
<h3>6.1. Metaheuristic cho GTSP (LNS, ACO) — 30 lần chạy</h3>
{tbl_e5}
<p>Vì heuristic DP-local-search đã gần tối ưu (gap ~0.005%), dư địa cải thiện rất nhỏ: LNS chỉ cải thiện
thêm ~0.4% trên instance khó nhất, ACO (ngân sách nhỏ, khởi tạo từ heuristic) hầu như không cải thiện.
Kiểm định Wilcoxon LNS vs ACO: LNS tốt hơn có ý nghĩa trên instance có cải thiện (p &lt; 1e-5), còn hai
instance còn lại hai bên bằng nhau (p = 1.0). Kết luận: với cỡ bài toán này, tối ưu hoá chủ yếu nằm ở
mô hình (chọn hướng quét) hơn là ở metaheuristic; metaheuristic phát huy khi m lớn hoặc khi thời gian là ràng buộc.</p>
<figure>{img_html('fig6_meta.png')}<figcaption>Hình 8. (a) So sánh heuristic/LNS/ACO (30 lần chạy, thanh lỗi σ);
(b) đường hội tụ ACO.</figcaption></figure>

<h3>6.2. Hướng cải tiến khác</h3>
<ul>
<li><b>Ràng buộc số lần quay/năng lượng:</b> thêm hạng λ·turns vào <i>W(u,v)</i> hoặc chi phí chuyển trạng thái
quan tâm năng lượng lên-xuống của UAV. (Trong mô hình hiện tại turns tăng khi tối ưu độ dài — đánh đổi
cần cân bằng theo ứng dụng.)</li>
<li><b>Đa giác canh tác thực tế:</b> kiểm trên dữ liệu <code>polygon_coverage_planning</code> (dạng ruộng dài, hẹp),
nơi lợi ích chọn hướng quét dự kiến còn lớn hơn.</li>
<li><b>Memetic GA / LKH-3:</b> dùng LKH giải ATSP sau Noon–Bean làm mốc chất lượng cao; hoặc GA với tìm kiếm cục bộ</li>
<li><b>Tăng tốc:</b> tiền xử lý delta cho local search (O(1)/ứng viên), giới hạn số khởi đầu thích nghi.</li>
</ul>

<!-- ===================== 7. KẾT LUẬN ===================== -->
<h2>7. Kết luận &amp; hạn chế</h2>
<p>Chúng tôi đã hiện thực hoàn chỉnh pipeline boustrophedon decomposition → sinh đường phủ → GTSP cho CCPP,
tự cài toàn bộ lõi thuật toán và mô hình hoá E-GTSP đúng theo tinh thần Bähnemann et al. Kết quả thực nghiệm
có kiểm định thống kê cho thấy GTSP giảm {saving('tsp-fixed','gtsp-heuristic'):.1f}% độ dài so với baseline,
giữ coverage ~99.8%, bộ giải heuristic gần tối ưu (gap 0.005%), phân rã đạt ~O(n log n), và Noon–Bean được
kiểm chứng trùng khớp DP chính xác.</p>
<p><b>Hạn chế.</b> (1) Hàm mục tiêu chỉ tối ưu độ dài nên số lần quay có thể tăng; (2) coverage/overlap đo bằng
rasterize lưới (xấp xỉ) chứ không giải tích; (3) GTSP giải chính xác chỉ tới m≈11, m lớn dùng heuristic;
(4) benchmark tổng hợp (gần tròn) chưa gồm đa giác canh tác thực; (5) chưa mô hình bán kính quay/động học
thực tế của UAV; (6) LNS/ACO ở mức minh hoạ, chưa tinh chỉnh tham số sâu.</p>

<!-- ===================== 8. TÀI LIỆU ===================== -->
<h2>8. Tài liệu tham khảo</h2>
<ol class="small">
<li>H. Choset. Coverage for robotics – A survey of recent results. <i>Autonomous Robots</i>, 2000.</li>
<li>E. Galceran, M. Carreras. A survey on coverage path planning for robotics. <i>Robotics and Autonomous Systems</i>, 2013.</li>
<li>R. Bähnemann et al. Revisiting Boustrophedon Coverage Path Planning as a Generalized Traveling Salesman Problem. <i>FSR</i>, 2019. (arXiv:1907.09224)</li>
<li>C. E. Noon, J. C. Bean. An efficient transformation of the generalized traveling salesman problem into the traveling salesman problem on digraphs. <i>Information Systems and Operations Research</i>, 1993.</li>
<li>E. Arkin, S. Fekete, J. Mitchell. Approximation algorithms for lawn mowing and milling. <i>Computational Geometry</i>, 2000.</li>
<li>M. Held, R. Karp. A dynamic programming approach to sequencing problems. <i>SIAM J. Appl. Math.</i>, 1962.</li>
<li>G. D. Toussaint. Solving geometric problems with the rotating calipers. <i>IEEE MELECON</i>, 1983.</li>
<li>E. G. Talbi. <i>Metaheuristics: From Design to Implementation</i>. Wiley, 2009.</li>
<li>D. Applegate et al. <i>The Traveling Salesman Problem: A Computational Study</i>. Princeton Univ. Press, 2006.</li>
<li>ethz-asl/polygon_coverage_planning (mã tham chiếu) — https://github.com/ethz-asl/polygon_coverage_planning</li>
</ol>

<!-- ===================== PHỤ LỤC ===================== -->
<div class="pb"></div>
<h2>Phụ lục A. Bảng phân công &amp; đóng góp</h2>
<p class="note">Nhóm điền tên/MSSV và tỷ lệ % đóng góp trước khi nộp (các ô để trống là chủ ý).
Mỗi thành viên phụ trách trọn vẹn ít nhất một phần (mã + báo cáo + video tương ứng).</p>
{table(["Thành viên", "MSSV", "Phần phụ trách (mã / báo cáo / video)", "% đóng góp"],
 [["………… (Nhóm trưởng)", "…………", "Điều phối, mô hình GTSP + Noon–Bean, tích hợp &amp; tái lập, Mục 2–3", "……%"],
  ["…………", "…………", "Boustrophedon decomposition + rotating calipers, Mục 3.1–3.2", "……%"],
  ["…………", "…………", "Sinh đường phủ + metric rasterize, Mục 3.3 &amp; 5.1", "……%"],
  ["…………", "…………", "Bộ giải GTSP (DP/heuristic), baseline TSP, Mục 3.5–3.6", "……%"],
  ["…………", "…………", "Thực nghiệm, thống kê, ablation, optimality gap, Mục 4–5", "……%"]])}

<h2>Phụ lục B. Khai báo sử dụng công cụ AI</h2>
<p>Theo yêu cầu mục 5.4 của đề, nhóm khai báo:</p>
<ul>
<li><b>Công cụ:</b> AI assistant tích hợp Copilot (trong VS Code) được dùng để hỗ trợ soạn mã mẫu,
dựng khung báo cáo và biên tập văn bản.</li>
<li><b>Phạm vi:</b> gợi ý cấu trúc mã nguồn và một số đoạn cài đặt; hỗ trợ trình bày báo cáo/biểu đồ.
Các thuật toán lõi, thiết kế thí nghiệm, kết quả và kết luận do nhóm tự kiểm chứng, chạy lại và chịu trách nhiệm.</li>
<li><b>Xác nhận:</b> mọi thành viên hiểu và giải thích được phần mình phụ trách (mã, chứng minh, độ phức tạp).</li>
</ul>

<h2>Phụ lục C. Cấu trúc mã nguồn, kiểm thử &amp; tái lập</h2>
<pre>Cấu trúc repo:
  src/bccpp/         geometry.py  generator.py  decomposition.py  coverage.py
                     tsp.py  gtsp.py  metrics.py  pipeline.py  stats.py
  tests/             30 unit test (geometry, decomposition, coverage, tsp/gtsp, pipeline)
  scripts/           run_experiments.py  make_figures.py  build_report.py
  results/           *.csv, figures/*.png, profiling.txt
  report/            report.html, BaoCao_ChuDe5_Boustrophedon_GTSP.pdf
  docs/              VIDEO_SCRIPT.md, PHAN_CONG_DONG_GOP.md
  requirements.txt, config.yaml, README.md

Tái lập toàn bộ:
  pip install -r requirements.txt
  python -m pytest tests -q
  python scripts/run_experiments.py          # sinh results/*.csv
  python scripts/make_figures.py             # sinh results/figures/*.png
  python scripts/build_report.py             # sinh report/*.pdf</pre>
<p>Lõi thuật toán (phân rã, sinh đường, GTSP/ATSP, TSP, metrics) được <b>tự cài</b>; thư viện ngoài chỉ dùng
cho tiện ích (numpy cho mảng/metric, matplotlib cho hình, pytest cho test). Toàn bộ thí nghiệm dùng seed cố định.
Danh sách 30 unit test kiểm: bất biến diện tích phân rã, tính x-monotone, rotating calipers đúng trên hình chữ nhật,
lawnmower phủ kín, đối xứng chiều ngược, TSP 2-opt không tệ hơn NN, Held–Karp khớp brute force, Noon–Bean = DP chính xác,
heuristic không vượt tối ưu và gap nhỏ, GTSP ≤ TSP-fixed end-to-end.</p>

</body></html>
"""


def build():
    html_path = os.path.join(REPORT_DIR, "report.html")
    pdf_path = os.path.join(REPORT_DIR, "BaoCao_ChuDe5_Boustrophedon_GTSP.pdf")
    with open(html_path, "w", encoding="utf-8") as f:
        f.write(HTML)
    print("[saved]", os.path.relpath(html_path, ROOT))

    chrome_candidates = [
        r"C:\Program Files\Google\Chrome\Application\chrome.exe",
        r"C:\Program Files (x86)\Microsoft\Edge\Application\msedge.exe",
        r"C:\Program Files\Microsoft\Edge\Application\msedge.exe",
    ]
    exe = next((c for c in chrome_candidates if os.path.exists(c)), None)
    if exe is None:
        print("Không tìm thấy Chrome/Edge để in PDF. Mở report/report.html và in thủ công.")
        return
    cmd = [
        exe, "--headless=new", "--disable-gpu", "--no-sandbox",
        "--no-pdf-header-footer", "--run-all-compositor-stages-before-draw",
        "--virtual-time-budget=8000",
        f"--print-to-pdf={pdf_path}", "file:///" + html_path.replace("\\", "/"),
    ]
    subprocess.run(cmd, timeout=180)
    if os.path.exists(pdf_path):
        print("[saved]", os.path.relpath(pdf_path, ROOT),
              f"({os.path.getsize(pdf_path)/1024:.0f} KB)")
    else:
        print("PDF chưa được tạo.")


if __name__ == "__main__":
    build()
