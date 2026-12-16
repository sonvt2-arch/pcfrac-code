# Vòng 12-C — SENS cắt, khe hình học: kết quả (16/12/2026)

Ghi trước: `GHI-TRUOC.md`. Tải: `tai.txt` (tai_khoi_nut; nx400 đọc từ dòng "step" của log, mọi ca đã sụt ≥ 10 % sau đỉnh,
F_init = F_max mọi ca; tệp `A_L12C_S_*_nx400_n4.txt`). θ: do_sens_pca (9-R) vs DG0 cùng lưới.

## Tải (e = F/F_DG0 − 1, cùng lưới)

| Sơ đồ | F_max nx200 | e nx200 | F_max nx400 | e nx400 | Phán quyết (2 %/5 %) |
|---|---|---|---|---|---|
| DG0 | 405,09 | — | 384,00 | — | — |
| cg1nmax (cực đại nút) | 318,08 | **−21,48 %** | 319,97 | **−16,67 %** | lệch / lệch |
| cg1nmean (trung bình nút) | 381,95 | −5,71 % | 370,95 | −3,40 % | lệch / lẫn |
| quad | 400,07 | −1,24 % | 382,35 | −0,43 % | khớp / khớp |
| cg1 (ghi đè) | 431,24 | +6,46 % | 421,87 | +9,86 % | lệch / lệch |

Đối chiếu kéo (khe hình học): cg1nmax −16,88/−13,76 %, cg1nmean −7,03/−5,33 % (nx200/400).

## Hướng nứt θ 6ℓ (nx200; Δθ so DG0 −51,24°)

| Sơ đồ | θ | Δθ | Hausdorff | Phán quyết (5°/10°) |
|---|---|---|---|---|
| cg1nmax | −44,95 | 6,29 | 9,9ℓ | lẫn |
| cg1nmean | −44,80 | 6,44 | 9,9ℓ | lẫn |
| quad | −48,33 | 2,91 | 3,8ℓ | không lệch |
| cg1 | −78,61 | 27,37 | 30,8ℓ | có độ lệch |

θ nx400: các ca đang lan nứt tới biên (chuỗi run 49465223834); chưa xong → báo, không vào phán quyết. Sẽ bổ sung bảng khi trường cuối có.

## Phán quyết câu hỏi chính (định trước)
cg1nmax e < −5 % ở CẢ hai lưới (−21,48 / −16,67 %) → **cực đại nút hụt tải ở SENS như ở kéo**, mức hụt lớn hơn kéo
(−21,5 so −16,9 % ở nx200) và giảm khi mịn lưới (21,5 → 16,7 %), cùng chiều hội tụ về DG0 như kéo.
Quad khớp DG0 ở cả hai lưới; cg1 ghi đè vượt tải và lệch hướng; trung bình nút hụt nhẹ, hội tụ về DG0.

## Đề xuất cho bài
Bài toán SENS cắt xác nhận kết luận của bài toán kéo: lưu H theo cực đại nút hụt tải đỉnh 17–21 % so DG0 và hội tụ chậm theo lưới, quad khớp DG0 trong 1,3 %, còn cg1 ghi đè vượt tải 6–10 % và lệch hướng nứt 27°.
