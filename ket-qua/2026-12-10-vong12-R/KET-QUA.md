# Vòng 12-R — kết quả (hậu xử lý, không mô phỏng mới)

Tiêu chí: `GHI-TRUOC.md` (commit 722a776, trước khi tính). Script: `code/vong12R.py` (assert: Richardson trên chuỗi giải tích, tái lập F_∞ = 701,32/p = 1,057/GCI 2,69 %, η DG0 khớp 11-J, vòng/bước khớp 12-K). Bảng thô đầy đủ: `bang.md`.

**Thiếu dữ liệu:** cg1 (ghi đè) nx800 dừng do hết giờ trước đỉnh (u = 5,21e-3, F = 688,84 đang tăng) → chỉ cận dưới, không Richardson, không η. cg1ng, dg1nut, cg1nmax_xtip chỉ có nx200/400. Log không ghi bộ nhớ (0 dòng RSS/MB).
**Một bổ sung sau ghi trước (nói rõ):** chuỗi đơn điệu nhưng phân kỳ (p ≤ 0) cũng coi là "Richardson không áp dụng" (chỉ xảy ra ở chuỗi đã hiệu chỉnh Gc của cg1nmax, cg1nmean); không ảnh hưởng phán quyết chính.

## N7 — so với F_∞ thay vì DG0 cùng lưới
| sơ đồ | lưới mịn nhất | F_max | e_∞ % | **phán quyết e_∞** | e_DG0 cùng lưới % (nhãn cũ) | Richardson riêng: p / F_∞,s / GCI % | e_∞∞ % | phân biệt được với DG0 tiệm cận? |
|---|---|---|---|---|---|---|---|---|
| dg0 | nx800 | 716,74 | +2,20 | TRUNG GIAN | 0 | 1,056 / 701,28 / 2,69 | 0,0 | — |
| quad | nx800 | 707,41 | +0,87 | **KHỚP** | −1,30 (KHỚP) | 1,353 / 700,92 / 1,15 | −0,06 | không |
| cg1l2 | nx800 | 706,44 | +0,73 | **KHỚP** | −1,44 (KHỚP) | 1,379 / 700,96 / 0,97 | −0,05 | không |
| cg1avg | nx800 | 718,85 | +2,50 | TRUNG GIAN | +0,30 (KHỚP) → đổi | 1,105 / 701,31 / 3,05 | 0,00 | không |
| cg1nmean | nx800 | 691,33 | −1,43 | **KHỚP** | −3,55 (TRUNG GIAN) → đổi | 2,713 / 690,78 / 0,10 | −1,50 | không |
| cg1nmax | nx800 | 644,04 | −8,17 | **LỆCH** | −10,14 (LỆCH) | không đơn điệu → 644,04 ± 1,79 % | −8,17 | **CÓ** |
| cg1 (ghi đè) | nx400 | 709,86 | +1,22 | KHỚP | −3,21 (TRUNG GIAN) → đổi | — (nx800 ≥ 688,84) | — | — |
| cg1ng | nx400 | 707,66 | +0,90 | KHỚP | −3,51 (TRUNG GIAN) → đổi | — | — | — |
| dg1nut | nx400 | 691,48 | −1,40 | KHỚP | −5,72 (LỆCH) → đổi | — | — | — |
| cg1nmax_xtip | nx400 | 719,36 | +2,57 | TRUNG GIAN | −1,92 (KHỚP) → đổi | — | — | — |

- **Nhãn đổi (16 ô sơ đồ×lưới, xem bang.md):** so F_∞, các sơ đồ hội tụ từ trên (cg1avg, xtip, quad/cg1l2/cg1 ở nx200) bị hạ nhãn (KHỚP → LỆCH/TRUNG GIAN), còn sơ đồ nằm dưới DG0 (cg1nmean, dg1nut, cg1, cg1ng, cg1l2 nx400) được nâng nhãn (LỆCH/TRUNG GIAN → KHỚP). Chỉ cg1nmax giữ LỆCH ở mọi lưới và mọi cách so.
- **Tiệm cận:** năm sơ đồ có 3 lưới (DG0, quad, cg1l2, cg1avg, cg1nmean) có F_∞ riêng trong 700,9–701,3 (cg1nmean 690,8) — không phân biệt được với DG0 trong GCI cộng (≈ 19–21 N/mm). cg1nmax là sơ đồ duy nhất có giới hạn khác (≈ 644, không đơn điệu, −8,2 %, ngoài mọi dải bất định).
- 9/10 sơ đồ ở lưới mịn nhất nằm trong GCI_ref 2,69 % quanh F_∞ (cả DG0 nx800 +2,20 %): ngưỡng 2 % không phân giải được các sơ đồ trừ cg1nmax — đúng như N7 nêu.
- **Hiệu chỉnh Gc hiệu dụng (K2):** F_c = F/√(1+h/2ℓ) làm chuỗi DG0 gần phẳng (687,0/691,5/695,3), Richardson suy biến (p = 0,21, F_∞,c = 720,4, GCI 10,8 %); chuỗi hiệu chỉnh của cg1nmax/cg1nmean phân kỳ. Phép hiệu chỉnh không cho tham chiếu tốt hơn và không đổi phán quyết của cg1nmax (−13,3 % so F_∞,c); không dùng làm phán quyết.

## N12 — cân bằng năng lượng
| sơ đồ | η = W_d/(Gc ΔΓ) nx200/400/800 | 1+h/2ℓ | ΔΓ/L (L = 0,5) |
|---|---|---|---|
| **dg0** | **1,098 / 1,179 / 1,175** | 1,25 / 1,125 / 1,0625 | 1,29 / 1,36 / 1,30 |
| quad | 1,044 / 1,057 / 1,152 | | 1,25 / 1,14 / 1,29 |
| cg1avg | 0,981 / 0,997 / 1,119 | | 1,90 / 1,48 / 1,37 |
| cg1nmean | 0,840 / 0,956 / 0,974 | | 1,84 / 1,50 / 1,13 |
| cg1l2 | 0,606 / 0,772 / 0,892 | | 2,73 / 1,97 / 1,33 |
| cg1nmax | 0,606 / 0,778 / 0,842 | | 1,60 / 1,50 / 1,26 |
| cg1 / cg1ng / dg1nut / xtip (nx200/400) | 0,72/0,80; 0,70/0,81; 0,96/1,08; 0,88/0,96 | | |

**Phán quyết DG0 (ngưỡng ghi trước): LẪN** — |η − 1| ≤ 0,15 ở nx200 nhưng 0,18 ở nx400/nx800. η của DG0 **không** đi theo Gc_eff/Gc: không giảm khi mịn (1,10 → 1,18 → 1,18 trong khi 1+h/2ℓ giảm 1,25 → 1,06), và vì ΔΓ là phiếm hàm mặt nứt rời rạc (đã chứa Gc_eff), phần dư 15–18 % là công cơ học tiêu tán vượt Gc·Γ_h, không phải Gc hiệu dụng. ΔΓ/L ≈ 1,3 ở mọi lưới (không về 1,06) cho thấy Γ_h cũng không hội tụ về độ dài hình học. Kết luận: tham chiếu DG0 cân bằng năng lượng chỉ ở mức ~18 %, và K2 (Gc_eff) giải thích độ trôi F_max nhưng không giải thích cân bằng năng lượng. Hạn chế: các chạy dừng ở giai đoạn khác nhau (F_cuối/F_max 0–0,23), bước sụt tải 1–2 bước nên ∫F du qua bước nhảy chỉ ước lượng, và ở nx800 251–399/550 bước có lần giải hư hỏng thất bại (SNES < 0). Sơ đồ nút có η < 1 ở lưới thô và tiến về 1 khi mịn — ngược chiều DG0.

## N10 — chi phí (log có sẵn)
| sơ đồ | vòng/bước tới đỉnh ×DG0 (nx200/400/800) | s/bước ×DG0 (nx200/400/800, chỉ tham khảo) |
|---|---|---|
| dg0 | 1 (7,83 / 7,61 / 7,49 vòng) | 1 (11,9 / 97 / 198 s) |
| quad | 1,02 / 1,01 / 1,02 | 0,95 / 1,13 / 3,04 |
| cg1nmax | 1,05 / 1,04 / 1,05 | 1,28 / 1,28 / 1,17 |
| cg1nmean | 1,02 / 1,07 / 1,03 | 1,15 / 1,26 / 1,21 |
| cg1avg | 0,95 / 0,98 / 1,00 | 0,99 / 0,87 / 2,69 |
| cg1l2 | 1,02 / 1,03 / 1,01 | 1,48 / 1,21 / 2,82 |
| cg1 | 1,06 / 1,03 / — | 3,44 / 1,62 / 1,87 |
| cg1ng / dg1nut / xtip | 1,04/1,02; 1,08/1,07; 0,92/0,99 | 3,33/1,65; 1,10/1,19; 0,97/0,94 |

**Phán quyết: TƯƠNG ĐƯƠNG** — vòng staggered/bước của mọi sơ đồ trong 0,92–1,08 lần DG0 ở mọi lưới. Thời gian tường/bước không so được chặt: mỗi chạy nx400/nx800 gồm nhiều chặng 5 h trên 2–6 loại CPU khác nhau (tỉ số 0,87–3,4, không có thứ tự theo sơ đồ; quad/cg1avg/cg1l2 nx800 ×2,7–3,0 trùng với nhóm chạy KD chịu CPU chậm hơn). Bộ nhớ: log không ghi; theo cấu tạo, H chiếm 1 (DG0), 4 (quad, 2×2 Gauss), ≈ 1 (sơ đồ nút) giá trị/phần tử — nhỏ so với u (2/nút) và d.

## Câu đề xuất cho bài
Measured against the Richardson limit of the DG0 reference (701 N/mm, GCI 2.7 %) instead of DG0 on the same mesh, every storage scheme except the nodal maximum lies within 2.5 % of it on the finest mesh and extrapolates to the same limit (700.9–701.3 N/mm; nodal mean 690.8), the nodal maximum alone converges to a different load (≈ 644 N/mm, −8 %), all schemes cost the same 7.4–8.5 staggered iterations per step, and the DG0 reference itself dissipates 10–18 % more work than Gc times its regularized crack surface, an excess that does not shrink with h and so is not the effective-toughness factor 1 + h/2ℓ.

XONG
