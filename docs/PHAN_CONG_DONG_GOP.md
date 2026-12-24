# Phụ lục — Phân công, đóng góp & khai báo

> **Điền thông tin nhóm trước khi nộp.** Mỗi thành viên phụ trách trọn vẹn ít nhất một phần
> (mã + báo cáo + video tương ứng). % đóng góp phải được **cả nhóm thống nhất và xác nhận**.
> Điểm cá nhân = điểm nhóm × hệ số cá nhân (0–1) dựa trên % đóng góp, lịch sử commit và phần trình bày video.

## A.1. Bảng phân công & đóng góp

| # | Họ và tên | MSSV | Vai trò | Phần phụ trách (mã / báo cáo / video) | % đóng góp |
|---|-----------|------|---------|----------------------------------------|-----------|
| 1 | ……………………… | …………… | Nhóm trưởng | Điều phối & nộp bài; mô hình GTSP + Noon–Bean (`gtsp.py`); tích hợp & tái lập; Báo cáo Mục 2, 3.4, 4.1; Video Phần 0–1, 5 | ……% |
| 2 | ……………………… | …………… | Thành viên | Boustrophedon decomposition + rotating calipers (`decomposition.py`, `geometry.py`); Báo cáo Mục 3.1–3.2; Video Phần 2 | ……% |
| 3 | ……………………… | …………… | Thành viên | Sinh đường phủ + metric rasterize (`coverage.py`, `metrics.py`); Báo cáo Mục 3.3, 5.1; Video Phần 3 | ……% |
| 4 | ……………………… | …………… | Thành viên | Bộ giải GTSP (DP/heuristic) + baseline TSP (`gtsp.py`, `tsp.py`, `pipeline.py`); làm unit test; Báo cáo Mục 3.5–3.6, 4.2; Video Phần 4 | ……% |
| 5 | ……………………… | …………… | Thành viên | Thực nghiệm, thống kê Wilcoxon, ablation, optimality gap, profiling (`scripts/`); Báo cáo Mục 4.3–4.5, 5, 6; Video Phần 5 (hỗ trợ) | ……% |

**Tổng:** 100% (mọi thành viên xác nhận: ☐ Đồng ý).

> Ghi chú: mỗi thành viên phải có **commit bằng tài khoản riêng** trên repo chung (khuyến khích branch + pull request),
> và **trình bày ≥ 4 phút** trong video. Thành viên không có commit hoặc không trình bày có thể bị trừ điểm cá nhân.

### Gợi ý đối chiếu commit (điền link/commit hash)

| Thành viên | Nhánh / PR | Số commit | Ghi chú |
|-----------|------------|-----------|---------|
| ……………………… | ……………………… | …… | ……………………… |
| ……………………… | ……………………… | …… | ……………………… |
| ……………………… | ……………………… | …… | ……………………… |
| ……………………… | ……………………… | …… | ……………………… |
| ……………………… | ……………………… | …… | ……………………… |

## A.2. Kiểm tra phân công theo yêu cầu đề (mục 5.2)

- [ ] Nhóm 4–5 người, có nhóm trưởng (điều phối, nộp bài qua LMS).
- [ ] Có người phụ trách tích hợp & tái lập (chạy lại toàn bộ từ README trên máy sạch).
- [ ] Mỗi thành viên phụ trách trọn vẹn ≥ 1 phần (thuật toán / chứng minh / khối thí nghiệm) gồm mã + báo cáo + video.
- [ ] Báo cáo không giới hạn trang; phụ lục ghi rõ người phụ trách chính từng mục.
- [ ] Video 20–25 phút; mỗi thành viên ≥ 4 phút; tên người trình bày hiển thị trên màn hình.
- [ ] % đóng góp được cả nhóm thống nhất & xác nhận.

## B. Khai báo sử dụng công cụ AI (bắt buộc theo mục 5.4)

| Nội dung | Khai báo |
|---|---|
| Công cụ AI | Trợ lý AI lập trình tích hợp trong VS Code (Copilot) |
| Phạm vi sử dụng | Gợi ý cấu trúc mã nguồn và một số đoạn cài đặt; soạn khung báo cáo, biểu đồ, kịch bản video |
| Phần do nhóm tự thực hiện & chịu trách nhiệm | Thiết kế thuật toán, kiểm chứng (unit test, đối chiếu DP/Noon–Bean), thiết kế thí nghiệm, chạy lại kết quả, phân tích & kết luận |
| Xác nhận của các thành viên | Mỗi thành viên hiểu và giải thích được mã nguồn, chứng minh, độ phức tạp phần mình trình bày: ☐ |

## C. Danh mục sản phẩm nộp (theo mục 6.1)

| Sản phẩm | Vị trí | Ghi chú |
|---|---|---|
| Báo cáo PDF | `report/BaoCao_ChuDe5_Boustrophedon_GTSP.pdf` | 18 trang, đủ Introduction → Conclusion, References, Phụ lục, khai báo AI |
| Mã nguồn + README | `src/`, `tests/`, `scripts/`, `README.md`, `requirements.txt`, `config.yaml` | Chạy lại toàn bộ từ README |
| Khung biểu đồ/kết quả | `results/` | 8 biểu đồ PNG, các bảng CSV, `profiling.txt` |
| Video thuyết trình | (đính kèm file/link) | Kịch bản chi tiết: `docs/VIDEO_SCRIPT.md` |
