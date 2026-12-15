# Vòng 12-D — kết quả (đo theo GHI-TRUOC.md, 15/12/2026)

Hồi quy: ĐẠT (khe hình học tứ giác dg0/cg1nmax/cg1nmean và `--cell tri` khía hàng nút dg0 trùng từng byte; khói tri + khe hình học EXIT=0).
Lưới tam giác P1 crossed, khe hình học, kéo, 4 nhân. Log: `ket-qua/2026-11-24-vong11-D/A_TD_*`, `A_TD2_*`.

## nx200 (run 48614446959, qua đỉnh ở chặng 1, không bước hỏng nào)

| ca | F_init (δ 0,10) | F_max | e_tri so DG0-tri | (A) | e_quad | e_tri/e_quad | (B) | θ 6ℓ (σ) |
|---|---|---|---|---|---|---|---|---|
| DG0 | 739,62 | 739,62 | — | — | — | — | — | 0,09° |
| cực đại nút (cg1nmax) | 603,86 | 603,86 | **−18,36 %** | lệch | −16,88 % | 1,09 | cùng dấu, cùng bậc | 0,28° |
| trung bình nút (cg1nmean, báo kèm) | 747,60 | 747,60 | +1,08 % | khớp | −7,03 % | −0,15 | khác dấu | 0,33° |

Phán quyết nx200 (cg1nmax): **KHÔNG gắn với phần tử tứ giác** — (A) lệch và (B) cùng dấu, cùng bậc.
Báo kèm: F_max DG0 tam giác thấp hơn DG0 tứ giác 3,71 % (739,62 so 768,10).

## nx400 — ca không xong, không vào phán quyết

Cả ba ca (dg0, cg1nmax, cg1nmean) dừng ở pha đàn hồi (u ≈ 1,3–1,6e-3, d < 0,01, chưa có lần sụt) vì 21 bước bộ giải hư hỏng
không hội tụ (SNES=-5) vượt `--maxbad`; chạy lại với `--dmaxit 200` (run 48884270893, TD2_*) vẫn hỏng y như vậy → nguyên nhân
không phải trần vòng lặp. F tại điểm dừng (191,78 / 225,31 / 200,20 N/mm) là giá trị bình nguyên, không phải đỉnh vỡ.

## Kết luận chung

Chỉ một lưới (nx200) cho phán quyết: **độ hụt tải của cực đại nút không gắn với phần tử tứ giác** — trên tam giác nó còn
nguyên (−18,36 % so −16,88 % trên tứ giác). Trung bình nút thì khác: trên tam giác nó khớp DG0 (+1,08 %), nên phần hụt
−7,03 % của trung bình nút trên tứ giác gắn với lưới tứ giác.

Ghi chú quy trình: lần gộp mã đầu (452d400) lỡ xoá `--refine-tip`/`--stagtol` khỏi main ~2 phút; đã sửa ở e6cf36f, huỷ hai run dựng trên commit lỗi (xem GHI-TRUOC, Theo dõi).

**Đề xuất cho bài:** Độ hụt tải đỉnh của đánh giá cực đại nút so với DG0 không phải hiện tượng riêng của phần tử tứ giác: trên lưới tam giác P1 cùng kích thước (nx200) nó là −18,4 %, cùng bậc với −16,9 % trên Q1.
