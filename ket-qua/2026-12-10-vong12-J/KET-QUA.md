# Vòng 12-J — kết quả (đo theo GHI-TRUOC.md, 11/12/2026)

Hồi quy: ĐẠT (AT2 dg0, AT2 cg1nmax, WU dg0 trùng từng byte; thử ngưỡng σ_c KHỚP: σ_peak 4611,1283 vs σ_c 4611,1278 MPa,
e = +0,0000 %, d dưới ngưỡng = 0; khói AT1 ×3 EXIT=0) → `--model AT1` gộp main (f615b32).
Ca chính: run 48614483071 (chay-noi-11D), cả 6 ca qua đỉnh ở chặng 1 (EXIT=0, "fracture peak confirmed"); chặng 2 huỷ vì thừa.
Log/loaddisp/θ: `ket-qua/2026-11-24-vong11-D/*J12_AT1_*`. Đo: `code/tai_khoi_nut.py` (F_init δ 0,10 = F_max ở mọi ca: sụt một bước sau đỉnh).

| ca | lưới | F_max (N/mm) | u đỉnh | e so DG0-AT1 | phân loại | e AT2 (cùng sơ đồ) | e_AT1/e_AT2 | θ 6ℓ |
|---|---|---|---|---|---|---|---|---|
| J12_AT1_dg0_geo_n1 | nx200 | 900,19 | 6,39e-3 | — | — | — | — | 0,18° |
| J12_AT1_cg1nmax_geo_n1 | nx200 | 702,99 | 4,99e-3 | **−21,91 %** | lệch | −16,88 % | 1,30 | 0,12° |
| J12_AT1_cg1nmean_geo_n1 | nx200 | 802,55 | 5,70e-3 | −10,85 % | lệch | −7,03 % | 1,54 | 0,01° |
| J12_AT1_dg0_geo_nx400_n4 | nx400 | 848,99 | 6,03e-3 | — | — | — | — | 0,13° |
| J12_AT1_cg1nmax_geo_nx400_n4 | nx400 | 701,16 | 4,98e-3 | **−17,41 %** | lệch | −13,76 % | 1,27 | 0,12° |
| J12_AT1_cg1nmean_geo_nx400_n4 | nx400 | 785,46 | 5,58e-3 | −7,48 % | lệch | −5,33 % | 1,40 | 0,08° |

Báo kèm: F_max DG0 AT1/AT2 = 900,19/768,10 (+17,2 %) ở nx200, 848,99/733,41 (+15,8 %) ở nx400. Độ lệch cg1nmax AT1 co theo lưới
(−21,91 → −17,41 %), cùng chiều với AT2; cực đại nút AT1 gần như đứng yên theo lưới (702,99 → 701,16) còn DG0 AT1 giảm 5,7 %.

## Phán quyết (quy tắc định trước, theo cg1nmax)
cg1nmax lệch (> 5 %) ở cả hai lưới → **độ nhạy theo nơi lưu H tồn tại ở AT1**. cg1nmean cũng lệch ở cả hai lưới.
Ngưỡng đàn hồi của AT1 không xoá độ nhạy mà làm nó lớn hơn AT2 khoảng 1,3–1,5 lần.

## Đề xuất một câu cho bài
Độ nhạy của tải đỉnh theo nơi lưu trường lịch sử không phải đặc thù của AT2: với AT1 (có ngưỡng đàn hồi), cực đại nút hụt 21,9 %/17,4 % và trung bình nút 10,9 %/7,5 % so với DG0 ở nx200/nx400, lớn hơn AT2 1,3–1,5 lần.
