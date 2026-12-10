# GHI TRƯỚC — vòng 12-R (N7, N12, N10). Viết trước khi tính; không đổi sau khi thấy số.

Chỉ hậu xử lý dữ liệu đã lưu (loaddisp_*, B_<tag>/*_buoc.txt, A_*.log). Không chạy mô phỏng mới. Script: `code/vong12R.py` (có assert tự kiểm).

## Dữ liệu dùng (khe hình học, AT2, ℓ = 0,01, Gc = 2,7; h/ℓ = 0,5 / 0,25 / 0,125)
| sơ đồ | nx200 | nx400 | nx800 |
|---|---|---|---|
| dg0 | KB n1 | KB n1 | KM n4 |
| quad | KD n1 | KD n1 | KD n4 |
| cg1nmax | KB n1 | KB n1 | KM n4 |
| cg1nmean | KB n1 | KB n1 | KM n4 |
| cg1avg | KB n1 | KB n1 | KD n4 |
| cg1l2 | KB n1 | KB n1 | KD n4 |
| cg1 (ghi đè, bản trước khi sửa) | KB n1 | KB n1 | KE n4 — **chưa tới đỉnh** (dừng do hết giờ ở u = 5,21e-3, F đang tăng): chỉ là cận dưới, không dùng Richardson |
| cg1ng | KD n1 | KD n1 | — |
| dg1nut | KF n1 | KF n1 | — |
| cg1nmax_xtip | KG n1 | KG n1 | — |
Loại: KE_WU/KI_WU (mô hình Wu, khác), KD_S (biến thể S), K_/KC (lặp lại cùng cấu hình). nx200/400 dùng n1 như 11-J.

## N7 — so với F_∞
- F_∞,ref = 701,32 N/mm (Richardson DG0, p = 1,057, GCI_fine = 2,69 %; phan-tich-H). e_∞ = (F_max − F_∞,ref)/F_∞,ref, mọi sơ đồ, mọi lưới có.
- Richardson riêng cho sơ đồ có 3 lưới đủ đỉnh (dg0, quad, cg1nmax, cg1nmean, cg1avg, cg1l2), r = 2, cùng công thức phan-tich-H: p = ln[(f1−f2)/(f2−f3)]/ln2, F_∞ = f3 + (f3−f2)/(2^p−1), GCI = Fs|f3−f2|/|f3|/(2^p−1), Fs = 1,25 nếu p ∈ (0,5; 4) ngược lại 3. Dãy không đơn điệu → không áp dụng; ghi F_∞ ≈ f3 ± |f3−f2|.
- Cùng quy trình cho chuỗi hiệu chỉnh Gc hiệu dụng F_c = F/√(1+h/2ℓ) (12-K K2); F_∞,c,ref = F_∞ Richardson của DG0 hiệu chỉnh (nếu không đơn điệu: f3 ± |f3−f2|).
- **Phán quyết chính** (mỗi sơ đồ, lưới mịn nhất có đỉnh): |e_∞| < 2 % → KHỚP; 2–5 % → TRUNG GIAN; ≥ 5 % → LỆCH. Kèm cờ "trong bất định tham chiếu" nếu |e_∞| ≤ GCI_ref (2,69 %).
- **Phán quyết phụ (tiệm cận)**: nếu sơ đồ có F_∞ riêng: e_∞∞ = (F_∞,s − F_∞,ref)/F_∞,ref, cùng ngưỡng 2/5 %; "không phân biệt được với DG0" nếu |F_∞,s − F_∞,ref| ≤ (GCI_s·F_∞,s + GCI_ref·F_∞,ref) (cộng tuyệt đối hai độ bất định).
- Phán quyết hiệu chỉnh Gc: cùng ngưỡng cho e_c = (F_c,mịn − F_∞,c,ref)/F_∞,c,ref.
- **So sánh cũ**: e_DG0 = (F − F_DG0 cùng lưới)/F_DG0 cùng lưới, cùng ngưỡng; liệt kê mọi (sơ đồ, lưới) mà nhãn đổi giữa e_DG0 và e_∞.

## N12 — cân bằng năng lượng
- Từ loaddisp: W = ∫F du (hình thang), W_d = W − ½F_cuối·u_cuối, ΔΓ = cột crack_extension cuối (= Γ_h(d) rời rạc − Γ_0, phiếm hàm mặt nứt AT2 trên lưới), L = 0,5 mm (dây chằng).
- η = W_d/(Gc·ΔΓ) (yêu cầu), so với Gc_eff/Gc = 1 + h/(2ℓ) = 1,25 / 1,125 / 1,0625. Kèm η_lig = W_d/(Gc·L) và ΔΓ/L.
- Lưu ý ghi trước: ΔΓ đo bằng phiếm hàm rời rạc nên đã chứa Gc_eff; cân bằng năng lượng đúng cho η ≈ 1, còn η_lig (độ dài hình học) mới là đại lượng nên ≈ 1 + h/2ℓ khi nứt đi hết dây chằng. η chỉ có nghĩa khi chạy đã đứt (F_cuối/F_max ≤ 0,25).
- **Phán quyết DG0** (ba lưới): NHẤT QUÁN nếu |η − 1| ≤ 0,15 ở cả ba lưới; KHÔNG NHẤT QUÁN nếu |η − 1| > 0,25 ở ít nhất một lưới; còn lại LẪN. Ghi thêm: η gần 1 hay gần 1 + h/2ℓ hơn (từng lưới), và xu hướng η theo h (Gc_eff dự đoán giảm khi mịn). Số nx200/400 (1,10/1,18) đã biết từ 11-J; nx800 chưa xem.

## N10 — chi phí
- Từ loaddisp: tổng vòng staggered tới đỉnh, TB vòng/bước tới đỉnh. Từ log: thời gian tường = Σ(EXIT − bắt đầu CHẶNG) chia số bước đã tính (bước khác nhau), số bước giải hư hỏng thất bại (SNES < 0) tới hết chạy, loại CPU các chặng. Bộ nhớ: lấy nếu log có dòng RSS/MB; không có thì ghi rõ và chỉ nêu số bậc tự do H/phần tử.
- Bảng chi phí tương đối so DG0 cùng lưới (vòng/bước, s/bước). Phán quyết: TƯƠNG ĐƯƠNG nếu vòng/bước mọi sơ đồ trong ±20 % DG0 ở mọi lưới; s/bước chỉ tham khảo (máy Actions khác nhau, nx800 nhiều chặng trên CPU khác nhau).
