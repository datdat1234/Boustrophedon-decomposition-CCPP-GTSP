# Kịch bản video thuyết trình — Chủ đề 5
## Boustrophedon decomposition & CCPP như bài toán GTSP

> **Tổng thời lượng:** ~23 phút (yêu cầu 20–25 phút).
> **Quy tắc đề bài:** mọi thành viên trình bày phần mình phụ trách, **≥ 4 phút/người**,
> có **tên người trình bày hiển thị trên màn hình**, có **demo/kết quả minh hoạ**.
> Video không cần quay mặt; có thể quay màn hình + voice-over. Nộp file hoặc link xem được.

Gợi ý kỹ thuật khi quay:
- Ghi màn hình IDE + slide + cửa sổ terminal chạy demo; bật webcam/ chèn tên người nói ở góc.
- Chèn slide tiêu đề ở đầu mỗi phần: `Phần X — <Họ tên> — <Nội dung>`.
- Demo **chạy thật** từ README (`pytest`, `run_experiments.py`, `make_figures.py`), không cắt ghép kết quả.
- Mỗi người tự mở **đúng file/đoạn mã mình phụ trách** khi giải thích thuật toán, chứng minh, độ phức tạp.

---

## Phần 0 — Mở đầu & tổng quan (0:00 – 1:30) — Nhóm trưởng
- Chào, giới thiệu nhóm, tên chủ đề: *Boustrophedon decomposition & CCPP như bài toán GTSP* (Nhóm II).
- Phát biểu bài toán CCPP trên đa giác có lỗ; mục tiêu: phủ kín, tối ưu quãng đường/số lần quay.
- Ý tưởng cốt lõi: **phân rã tế bào boustrophedon → sinh đường phủ mỗi tế bào → mô hình GTSP (E-GTSP) tối ưu đồng thời thứ tự + hướng quét**.
- Nêu 3 sản phẩm: báo cáo (18 trang), mã nguồn + README (30 unit test), video này.
- **Demo 10 giây:** mở `report/BaoCao_ChuDe5_Boustrophedon_GTSP.pdf` và Hình 6 (TSP-fixed vs GTSP).

---

## Phần 1 — Định nghĩa hình thức & độ phức tạp (1:30 – 6:30, ~5 phút) — Thành viên A
*Màn hình: slide + mở `report/report.html` Mục 2 và `src/bccpp/gtsp.py`.*

- **Input/Output/Hàm mục tiêu/Ràng buộc** (C1–C4): trình bày công thức
  `L(π) = Σ_k [ len(o_k) + ‖exit(o_k) − entry(o_{k+1})‖ ]`.
- **Quy dẫn về GTSP**: mỗi tế bào = 1 cluster; mỗi phương án (hướng quét × chiều) = 1 nút;
  chi phí gộp `W(u,v) = len(u) + ‖exit(u) − entry(v)‖`.
  Nhấn mạnh vì sao biểu diễn được "chọn hướng quét" của E-GTSP (Bähnemann et al. 2019).
- **Độ khó**:
  - Phân rã boustrophedon: **đa thức O(n log n)**.
  - Rotating calipers: **O(h)** trên bao lồi.
  - **GTSP, ATSP: NP-hard**; GTSP ⊇ TSP (cluster kích thước 1) — phác thảo quy dẫn từ chu trình Hamilton.
  - **Lawn mowing/CCPP tối ưu: NP-hard** (Arkin, Fekete & Mitchell 2000).
  - Noon–Bean: quy dẫn **đa thức** GTSP ⇄ ATSP ⇒ tương đương độ khó.
- **Trả lời câu hỏi giảng viên hay hỏi:** vì sao phải gộp `len(u)` vào cung? (để tổng chi phí chu trình
  GTSP = đúng tổng độ dài, mỗi tế bào tính 1 lần).
- *(4:30–6:30)* Chuyển sang **chứng minh Noon–Bean** (vẽ trên slide): chu trình 0 nội cluster, cung
  `(u, succ(w))` chi phí `c(u,w)+M`, vì sao `M` lớn buộc tour thăm mỗi cluster liên tục và bảo toàn chi phí.
  Mở `tests/test_tsp_gtsp.py::test_noon_bean_equals_exact_small` và `results/exp8_noonbean.csv`
  (sai khác lớn nhất = 0.0).

---

## Phần 2 — Boustrophedon decomposition & rotating calipers (6:30 – 11:30, ~5 phút) — Thành viên B
*Màn hình: `src/bccpp/decomposition.py`, `src/bccpp/geometry.py`, và chạy live demo.*

- **Ý tưởng sweep-line dọc**: sự kiện = hoành độ đỉnh; dải = khoảng giữa hai sự kiện;
  mặt cắt đa giác = tập khoảng y (even-odd). Tại sự kiện: 1–1 / split / merge.
- **Tế bào** = chuỗi khoảng liên tục 1–1; tế bào là vùng **x-monotone**.
- **Mã giả** `boustrophedon_decompose` (đưa lên slide); giải thích **danh sách cạnh hoạt động (active edges)**
  + `bisect` để đạt ~O(n log n) thay vì O(n²).
- **Bất biến & kiểm chứng:** tổng diện tích tế bào = diện tích đa giác; mở
  `tests/test_decomposition.py` (chạy `pytest tests/test_decomposition.py -v`).
- **Rotating calipers**: vì sao hướng track tối ưu song song cạnh có bề rộng nhỏ nhất
  (số track ≈ bề rộng⊥/swath). Trình bày công thức `width(n)` và thuật toán trên bao lồi.
- **Độ phức tạp** phân rã: O(n log n) thời gian, O(n) bộ nhớ; số tế bào O(n) và tăng theo số lỗ
  (mở `results/exp7_cells.csv`, Hình 7).
- **Demo live:** chạy
  `python -c "from bccpp.generator import random_polygon_with_holes; from bccpp.decomposition import boustrophedon_decompose; p=random_polygon_with_holes(3,22,2); d=boustrophedon_decompose(p); print(len(d.cells), d.n_split, d.n_merge)"`
  rồi mở Hình 8 (tế bào tô màu + đường phủ).

---

## Phần 3 — Sinh đường phủ & đo metric (11:30 – 16:00, ~4.5 phút) — Thành viên C
*Màn hình: `src/bccpp/coverage.py`, `src/bccpp/metrics.py`, chạy demo coverage.*

- **Lawnmower mỗi tế bào**: quay tế bào theo −track_angle; đặt `K=⌈extent/swath⌉` track cách đều
  (hai biên cách nửa swath → phủ kín, chồng lấn vừa đủ); duyệt xen kẽ 2 chiều; sinh `entry/exit/len/turns`.
- **Phương án ngược** = đảo polyline; đây là hai "nút" cho E-GTSP.
- **Tập hướng quét ứng viên**: single / orthogonal / caliper / full — giải thích `candidate_angles`
  và vì sao thử nhiều hướng giúp giảm độ dài (dẫn sang ablation Phần 5).
- **Metric chuẩn** (mục 3.1 đề bài): coverage %, overlap %, độ dài, số lần quay, thời gian.
  Trình bày **rasterize lưới bước swath/3**, even-odd vector hoá, điểm được phủ nếu cách đường đi ≤ swath/2;
  overlap = ô phủ ≥2 lần / ô phủ ≥1 lần.
- **Kiểm thử:** mở `tests/test_coverage_metrics.py` (lawnmower phủ kín hình chữ nhật >97%, đối xứng chiều ngược).
- **Demo live:** chạy một hàm sinh option + in `coverage, overlap` cho một đa giác mẫu.

---

## Phần 4 — Bộ giải GTSP & phân tích thuật toán (16:00 – 20:30, ~4.5 phút) — Thành viên D
*Màn hình: `src/bccpp/gtsp.py`, `src/bccpp/tsp.py`, `src/bccpp/pipeline.py`, `results/exp6_profiling.csv`.*

- **Bộ giải chính xác:** DP Held–Karp cho GTSP `O(m·o²·2^m·m)`; Held–Karp ATSP `O(n²·2^n)`
  dùng kiểm chứng Noon–Bean. Đây là **lower bound/tối ưu** cho instance nhỏ.
- **Heuristic đề xuất:** NN đa khởi đầu + **local search 2-opt/or-opt/swap** + **DP chọn lại phương án**
  `REOPT_OPTIONS` (O(m·o³)). Nhấn mạnh: GTSP **bất đối xứng** ⇒ 2-opt phải đánh giá đầy đủ `cycle_cost`
  (đây là lỗi chúng tôi đã sửa và kiểm bằng test — điểm cộng khi trình bày).
- **Baseline TSP:** greedy nearest-neighbor + 2-opt trên trọng tâm (đối xứng).
- **Đảm bảo tính đúng:** phân rã complete/deterministic; DP & Noon–Bean tối ưu chính xác;
  heuristic = không bảo đảm tối ưu (cực tiểu cục bộ); LNS/ACO = metaheuristic.
- **Độ phức tạp & profiling:** mở `exp6_profiling.csv` + `results/profiling.txt` — chỉ ra bước **giải GTSP chiếm ~98%** thời gian ở instance lớn (655/667 ms), phân rã <1 ms ⇒ hướng tối ưu.
- **Demo live:** chạy `pytest tests/test_tsp_gtsp.py -q` (Noon–Bean = exact, heuristic gap nhỏ).

---

## Phần 5 — Thực nghiệm, kết luận & hạn chế (20:30 – 24:00, ~3.5–4 phút) — Nhóm trưởng (hoặc Thành viên E)
> Lưu ý: cần để người này **≥ 4 phút**; có thể kéo 20:00 – 24:00.

*Màn hình: bảng + hình trong `results/`, `report.pdf` Mục 5.*

- **Thiết lập:** 30 đa giác có lỗ, seed cố định; swath 8; phương pháp tất định chạy 1 lần/instance,
  metaheuristic 30 lần; **Wilcoxon signed-rank** + median/IQR.
- **Kết quả chính** (Hình 2): GTSP giảm **9.6%** độ dài so với TSP-fixed (thắng 30/30, p<1e-5);
  chọn hướng đơn thuần giảm 6.2%, tối ưu đồng thời thêm 3.6%; coverage ~99.8%; overlap giảm 32.8→25.6%.
  Đánh đổi: GTSP dùng nhiều lần quay hơn TSP-fixed (do mục tiêu là độ dài) — nêu rõ như hạn chế/hướng mở rộng.
- **Ablation** (Hình 3, Bảng swath): chế độ hướng quét ảnh hưởng lớn (single vs full giảm ~11%);
  độ dài ~ Diện tích/swath; 2-opt cải thiện 2.74% TSP.
- **Optimality gap** (Hình 5): heuristic gap **0.005%** (max 0.03%), TSP-fixed gap 8.17%; Noon–Bean khớp tuyệt đối.
- **Metaheuristic** (Hình 8): heuristic đã gần tối ưu nên LNS chỉ cải thiện ~0.4%; ACO không vượt.
- **So với paper** Bähnemann (14%): cùng xu hướng; giải thích khác biệt (benchmark gần tròn vs ruộng thực tế,
  baseline đã có 2-opt, bộ giải LKH vs heuristic).
- **Kết luận & hạn chế:** tóm tắt đóng góp; nêu 6 hạn chế (mục tiêu độ dài, raster coverage, DP giới hạn m,
  benchmark tổng hợp, không mô hình động học/quay, metaheuristic chưa tinh chỉnh) và hướng mở rộng.
- **Demo cuối:** chạy `python scripts/run_experiments.py exp1` (nhanh) để cho thấy tái lập; mở Hình 6 (demo).

---

## Phân bổ thời gian (kiểm tra nhanh)

| Phần | Người trình bày | Bắt đầu | Kết thúc | Thời lượng |
|---|---|---|---|---|
| 0 Mở đầu | Nhóm trưởng | 0:00 | 1:30 | 1.5′ |
| 1 Định nghĩa & Noon–Bean | Thành viên A | 1:30 | 6:30 | 5′ |
| 2 Decomposition & calipers | Thành viên B | 6:30 | 11:30 | 5′ |
| 3 Coverage & metric | Thành viên C | 11:30 | 16:00 | 4.5′ |
| 4 Bộ giải & phân tích | Thành viên D | 16:00 | 20:30 | 4.5′ |
| 5 Thực nghiệm & kết luận | Nhóm trưởng/E | 20:30 | 24:00 | 3.5′ (+đệm) |

> Mỗi thành viên cần **≥ 4 phút**. Người trình bày phần 0 và phần 5 là cùng một người
> (tổng ~5 phút) — thoả quy định ≥ 4 phút/người.

## Checklist trước khi nộp video
- [ ] Tên người trình bày hiển thị ở đầu mỗi phần.
- [ ] Mỗi người ≥ 4 phút, mở đúng mã mình phụ trách.
- [ ] Có demo chạy thật (pytest / sinh đường / biểu đồ) và kết quả minh hoạ.
- [ ] Có giải thích thuật toán, chứng minh (Noon–Bean, bất biến) và độ phức tạp.
- [ ] Tổng thời lượng 20–25 phút.
- [ ] File/đường dẫn xem được không cần đăng nhập.
