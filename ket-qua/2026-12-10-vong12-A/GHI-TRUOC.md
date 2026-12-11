# Vòng 12-A — độ hụt cực đại nút có tiến về 0 khi h → 0? (ghi trước, 10/12/2026)

Câu hỏi: e(h) = (F_max − F_ref)/F_ref của cực đại nút (cg1nmax) — và kèm trung bình nút (cg1nmean), dg1nut —
có tiến về 0 khi h đầu khe → 0 không? Khe hình học kéo, AT2, ℓ = 0,01 (các ca KB/KM của vòng 11-A).

Số đã có (F_max, N/mm, `code/tai_khoi_nut.py`): DG0 768,10 / 733,41 / 716,74; cg1nmax 638,44 / 632,49 / 644,04;
cg1nmean 714,08 / 694,34 / 691,33 (nx200/400/800); dg1nut 706,83 / 691,48 (nx200/400, 11-F). F_∞(DG0) = 701,32
(phan-tich-H). e so DG0 cùng lưới: cg1nmax −16,88/−13,76/−10,14 %, cg1nmean −7,03/−5,33/−3,55 %, dg1nut −7,98/−5,72 %.

## (i) Không chạy — ngoại suy (script `ngoai_suy.py`, viết sau tệp này)
Với mỗi dãy e(h) (hai tham chiếu: F_DG0 cùng lưới; F_∞ = 701,32) và cả dãy F_max:
- 3 lưới (r = 2): p = ln((e1−e2)/(e2−e3))/ln 2; nếu e1−e2 và e2−e3 cùng dấu và 0,5 ≤ p ≤ 4: e(0) = e3 + (e3−e2)/(2^p−1),
  GCI_fine = 1,25·|e3−e2|/(2^p−1) (theo điểm %; với F: chia F3). Ngoài khoảng đó: "Richardson không áp dụng";
  báo kèm hồi quy luỹ thừa bình phương tối thiểu e = e0 + C·h^p (p tự do, chỉ mô tả) và mô hình log e = a + b·log2(h)
  (h* tại e = 0 = điểm cắt ngoại suy), không vào phán quyết.
- 2 lưới (dg1nut): bậc giả định p = 1 (như DG0, p_quan sát 1,06) và p = 2; e(0) = e2 + (e2−e1)/(2^p−1);
  GCI = 3·|e2−e1|/(2^p−1). Chỉ báo, không phán quyết.
- Phán quyết (i) cho cg1nmax và cg1nmean, mỗi tham chiếu: Richardson áp dụng được và |e(0)| < 2 % → "tiến về 0";
  |e(0)| > 5 % → "không tiến về 0"; còn lại → "lẫn"; không áp dụng được → "chưa xác định từ 3 lưới".

## (ii) Chạy — lưới làm mịn cục bộ quanh đầu khe
Mã (nhánh `vong12A-tinh-cuc-bo`, chỉ thêm): `--refine-tip R --refine-levels k [--refine-band 2]` — lưới Q1 tích
tenxơ phân cấp, bước (1/nx)/2^k trong |x−0,5|, |y−0,5| ≤ R, dải chuyển tiếp 2 ô thô mỗi cấp, bước 1/nx ngoài.
Khe hình học, nhân đôi nút, thứ tự nút/ô y hệt `_geom_build`. k = 0 tái lập lưới đều.
Hồi quy (`.github/workflows/hoi-quy-tinh.yml`, kết quả `hoi-quy/ket-luan.txt`): cũ (0261b8b) vs mới, nx200 40 bước,
dg0/cg1nmax/cg1nmean, từng byte loaddisp + H-INVARIANT; mới R 0,03 k 0 vs cũ (40 bước); mới nx200 R 0,5 k 1 vs cũ nx400
(5 bước, dg0 và cg1nmax) — từng byte; thử khói k 2, 1 và 2 nhân. CHỈ gộp vào main và chạy ca khi tất cả TRÙNG TỪNG BYTE
và thử khói EXIT = 0.

Ca (`.github/chay-noi-vong12-A.json`, workflow `chay-noi-11D.yml`, 4 nhân, args như KM nx800 nhưng
`--nx 400 --refine-tip 0.03 --refine-levels k`), tag `L12A_<hspace>_k<k>`:
- k = 1 (h đầu khe 1/800, 424² ≈ 180 nghìn ô): dg0, cg1nmax, cg1nmean — KIỂM CHUẨN so nx800 đều.
- k = 2 (1/1600, 476² ≈ 227 nghìn ô), k = 3 (1/3200, 584² ≈ 341 nghìn ô): dg0, cg1nmax, cg1nmean.

Đo (không đổi sau khi thấy số): F_max (và F_init δ 0,10) bằng `code/tai_khoi_nut.py`; θ 6ℓ bằng
`code/measure_kink.py --ell 0.01 --dmin 0.2 --x0 0.60 --ve` (báo kèm).
- Kiểm chuẩn, mỗi cách lưu: |F(k=1) − F(nx800 đều)|/F(nx800 đều) < 1 % → tin lưới cục bộ cho cách lưu đó;
  ≥ 1 % → các điểm k = 2, 3 của cách lưu đó "không tin" (chỉ báo, không vào phán quyết).
- e(h) mở rộng: e_k = (F_cách lưu,k − F_DG0,k)/F_DG0,k (cùng lưới cục bộ); kèm so F_∞(DG0) mới
  (Richardson DG0 trên k = 1, 2, 3 nếu áp dụng được; không thì 701,32).
- Phán quyết chính (cg1nmax, so DG0 cùng lưới, ở k = 3, h đầu khe 1/3200 = ℓ/32):
  |e| < 2 % → "độ hụt tiến về 0 (khớp DG0)"; e < −5 % → "không tiến về 0 trong tầm lưới";
  e > +5 % → "vượt DG0"; còn lại → "lẫn (độ hụt đang giảm)" nếu |e| giảm đơn điệu qua nx200…k3, không thì "lẫn".
  Cùng quy tắc cho cg1nmean (báo kèm). Ca không xong: báo, không vào phán quyết.
- Không viết vào bản thảo.

## Bổ sung quy trình (11/12, 13:55 UTC; trước khi có F_max nào, không đổi ngưỡng/phán quyết)
Chặng 1 (run 48611690048) chạy trên `dolfinx/dolfinx:stable` = v0.11. Lúc 13:04 UTC tag `stable` chuyển sang
v0.12.0; chặng 2 của cả 9 ca hỏng ngay (mpirun `prte-rmaps-base:alloc-error`, EXIT=1, không bước nào). Đã hủy run,
chạy tiếp từ điểm kiểm chặng 1 bằng `.github/workflows/chay-noi-12A.yml` (bản chép 11D, ghim container
`dolfinx/dolfinx:v0.11.0`, chặng 1 lấy artifact ck11d-<tag> của run 48611690048). Mọi bước của ca đều trên v0.11.
