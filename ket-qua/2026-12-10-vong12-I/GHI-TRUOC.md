# Vòng 12-I — độ nhạy thuật toán của độ hụt cực đại nút (ghi trước, 10/12/2026)

Câu hỏi: dấu và độ lớn độ hụt tải đỉnh của cực đại nút (cg1nmax; kèm trung bình nút cg1nmean) so với DG0 có bền với
(i) phép tách năng lượng, (ii) bước tải quanh đỉnh, (iii) dung sai staggered không?
Tham chiếu (amor, bước 1e-5, dung sai 1e-6; `ket-qua/2026-11-17-vong11-A`, nx200 khe hình học):
F_max DG0 768,10; cg1nmax 638,44 (e₀ = −16,88 %); cg1nmean 714,08 (e₀ = −7,03 %) N/mm.

## Ca (ghi trước) — `.github/chay-noi-vong12-I.json`, workflow `chay-noi-11D.yml`, tag `L12I_<biến thể>_<H>_geo_n1`, H ∈ {dg0, cg1nmax, cg1nmean}
Args gốc như KB_*_geo_n1 (AT2, ℓ 0,01, nx200, `--notch geom`, `--sharpnotch`, clamp, `--dung-tip 100`), chỉ đổi:
- SP: `--split spectral` (Miehe 2010, đã có trong mã).
- IS: `--split full` (không tách, đã có trong mã).
- DTH (bước ×0,5 quanh đỉnh): `--n1 400 --u1 0.004 --steps 1200` → bước 1e-5 đến u = 0,004 (dưới mọi đỉnh tham chiếu, u_đỉnh ≥ 4,83e-3), sau đó 5e-6.
- DT2 (bước ×2 quanh đỉnh): `--n1 400 --u1 0.004 --steps 600` → 1e-5 đến 0,004, sau đó 2e-5.
- TOL: `--stagtol 1e-7` (cờ mới: thoát vòng staggered khi max|Δg| < 1e-6 VÀ < 1e-7, tức chặt hơn 10×).

## Mã
Cờ `--stagtol` thêm trên nhánh `vong12-I-stagtol` (chỉ thêm; mặc định None giữ điều kiện cũ `dd < 1e-6`).
Hồi quy `.github/workflows/hoi-quy-stagtol.yml`: main (cũ) vs nhánh (mới), 40 bước, nx200 khe hình học, dg0 và cg1nmax,
so từng byte loaddisp và H-INVARIANT; thử khói `--stagtol 1e-7` 5 bước. Gộp vào main CHỈ khi trùng từng byte và khói EXIT=0;
sau đó mới kích hoạt chuỗi chạy.

## Đo (không đổi sau khi thấy số)
- F_max bằng `code/tai_khoi_nut.py`; θ 6ℓ bằng `code/measure_kink.py --ell 0.01 --dmin 0.2 --x0 0.60 --ve` (báo kèm).
- Với mỗi biến thể V: e_S^V = (F_S^V − F_DG0^V)/F_DG0^V (DG0 CÙNG biến thể); Δe = e_S^V − e₀_S (điểm %).
- Phán quyết mỗi biến thể, cho cg1nmax (chính) và cg1nmean (kèm, cùng quy tắc):
  bền: |Δe| < 1 điểm % và e_S^V < 0; không bền: |Δe| > 3 điểm % hoặc e_S^V ≥ 0 (đổi dấu); còn lại: lẫn.
- Kết luận chung cho mỗi S: mọi biến thể bền → "bền"; có biến thể không bền → "không bền (nêu biến thể)"; còn lại "lẫn".
- Kèm: độ dịch của chính DG0, (F_DG0^V − 768,10)/768,10 — không vào phán quyết.
- Ca không xong: báo, không vào phán quyết. Không viết vào bản thảo.
- Theo dõi 10/12: chạy chia hai tệp (cùng args): `-a` (SP, IS, DTH, DT2; mã main sẵn có) kích hoạt ngay; `-b` (TOL) chỉ sau khi hồi quy trùng từng byte và gộp main.
- Theo dõi 10/12 18h07: hồi quy run hoi-quy-stagtol trùng từng byte (dg0, cg1nmax), khói EXIT=0. Lần gộp đầu (10e0299) chép nhầm bản nhánh, xoá 83 dòng
  `--refine-tip` (vòng 12-A) trên main trong ~10 giây; sửa ngay ở ad92f33 (= 8156bb6 + đúng 4 dòng `--stagtol`). Huỷ hai run trên 10e0299, kích hoạt lại `-b`.
