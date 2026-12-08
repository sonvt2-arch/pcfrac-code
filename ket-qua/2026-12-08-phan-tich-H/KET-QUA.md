# KẾT QUẢ — phân tích nơi lưu H và ngoại suy Richardson (hậu xử lý, không mô phỏng mới)

Định nghĩa và ngưỡng: xem GHI-TRUOC.md (ghi trước khi tính). Script: phan_tich_H.py. Bảng thô: KET-QUA_bang.md (bản sao bên dưới).

**Thiếu dữ liệu (nói rõ):** trường H không được lưu (`truong/*.h5` chỉ có `damage` ở bước cuối), nên không tính được ∫H và H trung bình trên dải |y−0,5| ≤ 2ℓ, x ≥ 0,5. Thay bằng ∫H trên hộp R (x∈[0,5; 0,5+4ℓ], |y−0,5|≤4ℓ) = intH_T+intH_B ghi sẵn ở mỗi bước. Cột "tại u_đỉnh DG0" và "đỉnh riêng" chỉ để tham khảo; ở các cách lưu đã vỡ trước u_đỉnh DG0 (cg1, cg1l2, cg1nmax, cg1nmean) cột "u_đỉnh DG0" là giá trị sau vỡ, không có nghĩa. Kết luận chỉ dựa vào bước 0,8·u_đỉnh DG0 (đã ghi trước).

## Tóm tắt
- (a) **LẪN**: ρ = +0,829 (nx200; 3/6 cùng hạng) và +0,943 (nx400; 4/6 cùng hạng). Xu hướng đúng chiều giả thuyết (H lớn ↔ F_max thấp; cg1nmax có H lớn nhất, F_max thấp nhất), nhưng chỉ nx400 vượt 0,886, nx200 không; cặp cg1/cg1nmean/cg1l2 ở giữa bị hoán đổi nhẹ. Hạng theo ∫H trên hộp R (không phải dải 2ℓ). Với cả quy tắc đếm hạng (≥5/6 hoặc ≤3/6) cũng ra lẫn.
- (b) F_max DG0: p = 1,057, F_∞ = 701,32 N/mm, GCI_fine = 2,69 % (Fs 1,25). Trung bình nút: p = 2,713, F_∞ = 690,79, GCI = 0,10 %. Cực đại nút: dãy không đơn điệu (638,44; 632,49; 644,04) → Richardson không áp dụng; lấy 644,04 ± 11,55 (1,79 %).
- e so F_∞(DG0): DG0 +9,52 / +4,58 / +2,20 %; cực đại nút −8,97 / −9,81 / −8,17 %; trung bình nút +1,82 / −1,00 / −1,42 % (nx200/400/800).
- Độ lệch so F_∞(DG0) ở lưới mịn nhất: cực đại nút −8,17 % → **vẫn > 5 %**; trung bình nút −1,42 % → **không còn > 2 %** (so DG0 cùng lưới nx800 vẫn −3,55 %, vì DG0 còn hội tụ từ trên xuống). Lưu ý: F_∞ của DG0 chỉ ổn ở mức GCI 2,7 % và p≈1; nx800 chạy 4 nhân.


## nx200  (u_đỉnh DG0 = 5.9400e-03; bước trước đỉnh u = 4.7500e-03, 0,8·u_đỉnh = 4.7520e-03)

| cách lưu | F_max | ∫H_R (0,8u) | H̃ trung bình | hạng H (giảm) | hạng F_max (tăng) | ∫H_R (u_đỉnh DG0) | ∫H_R (đỉnh riêng) |
|---|---|---|---|---|---|---|---|
| dg0 | 768.10 | 5.7431e-02 | 1.7947e+01 | 5 | 5 | 1.6359e-01 | 1.6359e-01 |
| cg1 | 739.42 | 6.6714e-02 | 2.0848e+01 | 2 | 4 | 1.7858e+01 | 1.6537e-01 |
| cg1l2 | 738.03 | 6.0738e-02 | 1.8981e+01 | 4 | 3 | 4.9737e+01 | 1.4887e-01 |
| cg1avg | 782.44 | 5.5984e-02 | 1.7495e+01 | 6 | 6 | 1.2831e-01 | 1.6274e-01 |
| cg1nmax | 638.44 | 1.0216e-01 | 3.1925e+01 | 1 | 1 | 5.3335e+01 | 1.3642e-01 |
| cg1nmean | 714.08 | 6.6705e-02 | 2.0845e+01 | 3 | 2 | 3.5410e+01 | 1.5116e-01 |

Spearman ρ(−H, F_max): bước 0,8u = **+0.829** (số cách lưu cùng hạng 3/6); tại u_đỉnh DG0 = +0.943; tại đỉnh riêng = -0.714

## nx400  (u_đỉnh DG0 = 5.6200e-03; bước trước đỉnh u = 4.5000e-03, 0,8·u_đỉnh = 4.4960e-03)

| cách lưu | F_max | ∫H_R (0,8u) | H̃ trung bình | hạng H (giảm) | hạng F_max (tăng) | ∫H_R (u_đỉnh DG0) | ∫H_R (đỉnh riêng) |
|---|---|---|---|---|---|---|---|
| dg0 | 733.41 | 5.2564e-02 | 1.6426e+01 | 5 | 5 | 1.3830e-01 | 1.3830e-01 |
| cg1 | 709.86 | 5.7501e-02 | 1.7969e+01 | 2 | 3 | 9.8405e+01 | 1.3556e-01 |
| cg1l2 | 715.21 | 5.4155e-02 | 1.6923e+01 | 4 | 4 | 8.2512e+01 | 1.3110e-01 |
| cg1avg | 739.04 | 5.2006e-02 | 1.6252e+01 | 6 | 6 | 1.2262e-01 | 1.3791e-01 |
| cg1nmax | 632.49 | 7.2189e-02 | 2.2559e+01 | 1 | 1 | 1.0399e+02 | 1.1146e-01 |
| cg1nmean | 694.34 | 5.7048e-02 | 1.7827e+01 | 3 | 2 | 6.5160e+01 | 1.3610e-01 |

Spearman ρ(−H, F_max): bước 0,8u = **+0.943** (số cách lưu cùng hạng 4/6); tại u_đỉnh DG0 = +0.829; tại đỉnh riêng = -0.714

**Kết luận (a), theo ngưỡng ghi trước: LẪN** (ρ nx200 = +0.829, nx400 = +0.943).

## (b) Richardson (h/ℓ = 0,5; 0,25; 0,125)

| đại lượng | p | F_∞ | GCI_fine % | Fs | ghi chú |
|---|---|---|---|---|---|
| DG0 | 1.057 | 701.32 | 2.69 | 1.25 |  |
| cực đại nút | — | — | — | — | KHÔNG đơn điệu ((638.44, 632.49, 644.04)); Richardson không áp dụng; thay: F_∞≈f3=644.04 ± |f3−f2|=11.55 (1.79 %) |
| trung bình nút | 2.713 | 690.79 | 0.10 | 1.25 |  |

F_∞(DG0) = 701.32. Độ lệch e = (F_max−F_∞)/F_∞ (%):

| cách lưu | nx200 | nx400 | nx800 |
|---|---|---|---|
| DG0 | +9.52 | +4.58 | +2.20 |
| cực đại nút | -8.97 | -9.81 | -8.17 |
| trung bình nút | +1.82 | -1.00 | -1.42 |

Độ lệch cực đại nút / trung bình nút so với DG0 (%):

| so với | cực đại nút nx200/400/800 | trung bình nút nx200/400/800 |
|---|---|---|
| DG0 cùng lưới | -16.88 / -13.76 / -10.14 | -7.03 / -5.33 / -3.55 |
| F_∞(DG0) (nx800) | -8.17 (ngưỡng 5 %) | -1.42 (ngưỡng 2 %) |

## Câu cho bài (tiếng Anh, US)
We did not measure the driving energy itself, but the stored history field H integrated over a 4ℓ box ahead of the notch tip, taken at 0.8 of the DG0 peak displacement, ranks the six storage schemes in nearly the opposite order of their peak loads (Spearman ρ = 0.83 and 0.94 on the two coarser meshes); the evidence is therefore suggestive rather than conclusive. Richardson extrapolation of the DG0 peak load gives F∞ ≈ 701 N/mm (observed order 1.06, GCI 2.7 %), so the nodal-mean variant lies within 2 % of the extrapolated value on the finest mesh, whereas the nodal-maximum variant remains about 8 % below it and is not monotone in h.

XONG
