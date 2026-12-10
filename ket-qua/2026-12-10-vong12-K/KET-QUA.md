# Vòng 12-K — kết quả

Danh sách điểm yếu mới: `DIEM-YEU-MOI.md` (N1–N15). Tiêu chí K1/K2: `GHI-TRUOC.md` (commit 742b4db, trước khi tính).

## K1 — chi phí theo cách lưu H (log có sẵn, khe hình học, 1 nhân; script `code/vong12K_chiphi.py`)
| sơ đồ | nx200: vòng stagg tới đỉnh | TB/bước | nx400: vòng stagg tới đỉnh | TB/bước |
|---|---|---|---|---|
| dg0 | 4653 | 7,83 | 4275 | 7,61 |
| quad | 4583 | 8,01 | 4227 | 7,71 |
| cg1 (ghi đè) | 4732 | 8,30 | 4239 | 7,82 |
| cg1nmax | 3981 | 8,24 | 3761 | 7,90 |
| cg1nmean | 4382 | 8,01 | 4286 | 8,10 |
| cg1l2 | 4535 | 8,00 | 4270 | 7,82 |
| cg1avg | 4523 | 7,45 | 4220 | 7,44 |
Trung vị năm sơ đồ nút: 8,01 (nx200), 7,82 (nx400); dg0/quad = 0,98/1,00 và 0,97/0,99 lần trung vị.
Thời gian tường/bước (kèm, máy Actions khác nhau): nx200 dg0 11,9 s, quad 11,3 s, sơ đồ nút 11,8–40,8 s.
**Phán quyết: chi phí tương đương** (trong ±20 %). Bộ nhớ: quad 4 giá trị/phần tử, DG0 1, sơ đồ nút ≈ 1/phần tử — chênh không đáng kể so với trường u, d.

## K2 — Gc hiệu dụng (Gc_eff = Gc(1 + h/(2ℓ)), AT2, phần tử bậc một)
| lưới | h/ℓ | F_max DG0 | hệ số √(1+h/2ℓ) | F_corr |
|---|---|---|---|---|
| nx200 | 0,5 | 768,10 | 1,1180 | 687,01 |
| nx400 | 0,25 | 733,41 | 1,0607 | 691,45 |
| nx800 | 0,125 | 716,74 | 1,0308 | 695,34 |
Biên độ thô 51,36 N/mm; sau hiệu chỉnh 8,33 (tỉ số 0,16 < 1/3). **Phán quyết: phần lớn độ trôi tải tham chiếu theo lưới là Gc hiệu dụng.**
Kèm: F_corr của cg1nmax 571,0/596,3/624,8 (tăng theo lưới, không "gần như không đổi" như bài viết); e không đổi vì cùng hệ số.

## Câu đề xuất cho bài
The DG0 peak load falls with the mesh mainly because the effective fracture energy of AT2 on a first-order mesh, Gc(1 + h/2ℓ), falls: scaled by √(1 + h/2ℓ) the three DG0 peaks lie within 1.2% (687–695 N/mm), and storing H at quadrature points or per element costs the same number of staggered iterations as any nodal rule (7.4–8.3 per step).

## Vòng đã mở (session con, báo thẳng session mẹ khi xong)
| vòng | điểm | session |
|---|---|---|
| 12-L khe hình học trên lưới nhiễu (đối xứng → kiểm đường nứt tầm thường; tán xạ hạt giống) | N1 | session_013DEHa4L5ZfW4P8a4icSnPi |
| 12-M bỏ max theo thời gian (chỉ VI) + staggered một lượt | N2, N3 | session_013DEHa4Rqb9aWpg1c5wCqXQ |
| 12-N bậc hội tụ cấp toán tử, trường đóng băng (trơn + Williams) | N4 | session_013DEHa5JsujYtz7TR8fnqif |
| 12-O chuyển vị Q2 | N5 | session_013DEHa5K3aSZMjjkACjz7XE |
Điểm chỉ cần chữ: N6–N15 (xem DIEM-YEU-MOI.md).

XONG
