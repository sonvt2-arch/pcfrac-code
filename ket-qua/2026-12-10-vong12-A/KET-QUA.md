# KẾT QUẢ — Vòng 12-A: độ hụt cực đại nút khi h → 0 (15/12/2026)

Quy tắc, ngưỡng, phán quyết: `GHI-TRUOC.md` (ghi 10/12, trước mọi số mới). Hồi quy mã `--refine-tip/--refine-levels`:
`hoi-quy/ket-luan.txt` — mã cũ/mới trùng từng byte (dg0, cg1nmax, cg1nmean), k = 0 ≡ lưới đều, nx200 R 0,5 k 1 ≡ nx400 đều
(từng byte); khói k 2 chạy 1 và 2 nhân EXIT = 0. Ca chính: run 48611690048 (chặng 1) + 48796026012 (`chay-noi-12A.yml`, ghim
dolfinx v0.11.0; xem phần bổ sung trong GHI-TRUOC). Log/loaddisp/góc: `ket-qua/2026-11-24-vong11-D/*L12A*`. Số: `mo_rong.py`
→ `mo_rong_ket_qua.md`; ngoại suy không chạy: `ngoai_suy.py` → `ngoai_suy_ket_qua.md`.

## (ii) Kiểm chuẩn lưới mịn cục bộ (k = 1, h đầu khe 1/800, 180 nghìn ô) so nx800 đều (640 nghìn ô)

| cách lưu | k = 1 cục bộ | nx800 đều | chênh | ngưỡng 1 % |
|---|---|---|---|---|
| DG0 | 716,76 | 716,74 | +0,003 % | tin |
| cực đại nút | 643,97 | 644,04 | −0,011 % | tin |
| trung bình nút | 691,34 | 691,33 | +0,001 % | tin |

## (ii) e(h) mở rộng (F_max, N/mm; `code/tai_khoi_nut.py`; F_init δ 0,10 = F_max ở mọi ca)

| h đầu khe | DG0 | cực đại nút | e so DG0 cùng lưới | e so F_∞ mới | trung bình nút | e so DG0 | e so F_∞ mới |
|---|---|---|---|---|---|---|---|
| 1/200 đều | 768,10 | 638,44 | −16,88 % | −8,97 % | 714,08 | −7,03 % | +1,81 % |
| 1/400 đều | 733,41 | 632,49 | −13,76 % | −9,82 % | 694,34 | −5,33 % | −1,00 % |
| 1/800 đều | 716,74 | 644,04 | −10,14 % | −8,17 % | 691,33 | −3,55 % | −1,43 % |
| 1/800 cục bộ | 716,76 | 643,97 | −10,16 % | −8,18 % | 691,34 | −3,55 % | −1,43 % |
| 1/1600 cục bộ | 709,16 | 658,58 | −7,13 % | −6,10 % | 693,76 | −2,17 % | −1,08 % |
| 1/3200 cục bộ | 705,31 | 672,66 | **−4,63 %** | −4,09 % | 696,87 | **−1,20 %** | −0,64 % |

- DG0 Richardson trên 1/800–1/1600–1/3200 (cục bộ): p = 0,98, **F_∞ = 701,36 N/mm**, GCI 0,70 % (trùng 701,32 của 3 lưới đều).
- Cực đại nút: F_max tăng đơn điệu từ 1/400 (632 → 644 → 659 → 673) trong khi DG0 giảm; |e| giảm đơn điệu qua 5 lưới,
  mỗi lần chia đôi h bớt 3,0 / 2,5 điểm. Richardson 3 lưới mịn: p = 0,27 (ngoài [0,5; 4], không áp dụng); mô hình log
  (mô tả) cắt e = 0 ở h ≈ 1/10 000 (ℓ/100).
- Trung bình nút: |e| giảm đơn điệu, 1,20 % ở 1/3200; p = 0,50 (biên, không áp dụng).
- θ 6ℓ (báo kèm): |θ| ≤ 0,03° ở cả 9 ca.

## (i) Ngoại suy chỉ từ 3 lưới đều (không chạy) — `ngoai_suy_ket_qua.md`
Cực đại nút: so DG0 cùng lưới p = −0,21, so F_∞ không đơn điệu → "chưa xác định từ 3 lưới". Trung bình nút: so DG0 p = −0,06
→ chưa xác định; so F_∞ p = 2,71, e(0) = −1,50 %, GCI 0,10 % → "tiến về 0". dg1nut (2 lưới, chỉ báo): e(0) so DG0 =
−3,46 % (p = 1) / −4,96 % (p = 2). Dự báo mô hình log từ (i) cho cực đại nút ở 1/3200 là −3,4 %; số đo −4,63 %.

## Phán quyết (theo ngưỡng ghi trước)
- Kiểm chuẩn: **ĐẠT** cả ba cách lưu (< 0,02 %) → điểm 1/1600, 1/3200 được tin.
- Cực đại nút, so DG0 cùng lưới ở h = 1/3200 (ℓ/32): e = −4,63 % ∈ [2; 5] %, |e| giảm đơn điệu →
  **LẪN (độ hụt đang giảm)**: độ hụt co dần về 0 theo h nhưng ở ℓ/32 vẫn còn 4,6 %.
- Trung bình nút: e = −1,20 % → **độ hụt tiến về 0 (khớp DG0)**.

## Đề xuất cho bài
The nodal-maximum deficit is a discretization error that shrinks monotonically with tip refinement—from 16.9 % at h = ℓ/2 to 4.6 % at h = ℓ/32 (locally refined meshes reproduce the uniform h = ℓ/8 peak loads within 0.02 %)—so nodal-maximum storage converges toward the DG0 peak load, but too slowly (about 2.5–3 percentage points per mesh halving) to be usable at practical resolutions, whereas the nodal mean is within 1.2 % of DG0 at h = ℓ/32.
