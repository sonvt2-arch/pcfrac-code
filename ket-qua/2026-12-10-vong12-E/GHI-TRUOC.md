# Vòng 12-E — WU có ngưỡng với tham số nhất quán (ghi trước, 10/12/2026)

Tiền đề: `ket-qua/2026-12-08-vong11-I/KIEM-THANG-WU.md` — các lượt WU trước dùng bộ lai (ft = 3,5 bê tông cứng trong mã + E, Gc thép) → l_ch = E·Gc/ft² ≈ 46 m ≫ mẫu: bài toán bền, F gần như không nhạy cách lưu H, θ chọn nhánh ±30° theo nhiễu.
Câu hỏi: với bộ (E, ν, Gc, ft, ℓ) nhất quán, l_ch cùng cỡ dây chằng (lan nứt thật, không phải bài toán bền), cách lưu H ở nút (cg1nmax, cg1nmean, cg1) có làm lệch F_max so với DG0 như ở AT2 (cg1nmax −16,9/−13,8/−10,1 %; cg1nmean −7,0/−5,3 %) không?

## Tham số (chọn trước, lý do)
| đại lượng | giá trị | nguồn / lý do |
|---|---|---|
| E | 33 000 MPa | EC2 (EN 1992-1-1, Bảng 3.1) C30/37: E_cm = 33 GPa |
| ν | 0,20 | bê tông, EC2 3.1.3 |
| ft | 2,9 MPa | EC2 C30/37: f_ctm = 2,9 MPa |
| Gc | 2,55·10⁻⁴ N/mm | chọn để l_ch = E·Gc/ft² = **1,00 mm** (dây chằng b = 0,5 mm → b/l_ch = 0,5) |
| ℓ | 0,01 mm | như mọi vòng trước; WU đòi a1 = 4 l_ch/(π ℓ) = 127 ≥ 3/2 ✓ |
| suy ra | w_c = 2Gc/ft = 1,76·10⁻⁴ mm; u_đàn hồi = ft·L/E = 8,8·10⁻⁵ mm; H_crit = ft²/2E = 1,274·10⁻⁴ | |

Lý do thang: Gc thật của C30/37 theo fib Model Code 2010 (5.1-9) G_F = 73·f_cm^0,18 = 73·38^0,18 ≈ 0,14 N/mm → l_ch thật ≈ 550 mm (Hillerborg, Modéer, Petersson 1976). Phase-field/kết dính chỉ phụ thuộc các nhóm không thứ nguyên b/l_ch, ℓ/l_ch, h/ℓ (phân tích thứ nguyên, hiệu ứng kích thước Bažant): mẫu 1 mm với Gc chia 550 tương đương mẫu C30/37 thật cạnh ≈ 0,55 m, dây chằng ≈ 0,28 m (cỡ dầm thí nghiệm RILEM). Ứng suất danh nghĩa F/b giống hệt; ℓ/l_ch = 0,01. Đây là bộ "nhất quán" duy nhất giữ được E, ν, ft bê tông thật trên hình học 1 mm của chiến dịch.

Lưới: ℓ = 0,01 mm; **nx400 (h/ℓ = 0,25)** và **nx600 (h/ℓ = 0,167)**, cả hai ≤ 0,25. (nx800 bỏ vì AT2 nx800 cần > 10 chặng; hàng đợi đông.)

## Mã
Thêm cờ `--ft` (mặc định None → ft = 3,5 như cũ; chỉ thêm 2 khối, không sửa dòng cũ), nhánh `vong12-E-ft`. Hồi quy cũ (0261b8b) vs mới, không đặt --ft: WU dg0/cg1/cg1nmax/cg1nmean + AT2 dg0, nx200 khe hình học, so từng byte loaddisp và H-INVARIANT; thử khói bộ mới 8 bước (log phải in w_c = 0,00018, H_crit = ft²/2E = 1,2742e-04). Chỉ gộp main khi trùng từng byte.

## Ca (8) — `.github/chay-noi-vong12-E.json`, workflow `chay-noi-11D.yml` (ds = tệp đó), log vào `ket-qua/2026-11-24-vong11-D/` (chấp nhận như 11-E/11-I)
Tag `LE_WUc_<hspace>_geo_nx<N>_n4`, hspace ∈ {dg0, cg1, cg1nmax, cg1nmean}, N ∈ {400, 600}, 4 nhân (11-H: n1 = n4).
Đối số chung: `--model WU --ell 0.01 --grip clamp --split amor --sharpnotch --E 33000 --nu 0.2 --Gc 2.55e-4 --ft 2.9 --n1 200 --u1 2e-4 --load tension --steps 600 --umax 1.4e-3 --notch geom --maxbad 100000 --dung-tip 20 --nx N --hspace H --do-B B_<tag>`
(bước mịn 1·10⁻⁶ mm ≈ 1 % u_đỉnh dự kiến; dừng khi a_tip ≥ 20ℓ và đã sụt ≥ 10 % — đủ cho θ 6ℓ tại x0 0,60.)
Chuỗi cạn chặng chưa qua đỉnh: tải artifact ck11d-<tag> vào ket-qua/diem-kiem rồi kích hoạt lại.

## Đo (quy tắc ghi trước, không đổi sau khi thấy số)
- F_max (và F_init δ 0,10) bằng hàm `khoi_nut` của `code/tai_khoi_nut.py` (in 4 chữ số). e = (F_max − F_max,DG0)/F_max,DG0, **cùng lưới**. |e| < 2 % "khớp", > 5 % "lệch", còn lại "lẫn".
- θ 6ℓ: `code/measure_kink.py --ell 0.01 --dmin 0.2 --x0 0.60 --ve` trên trường cuối; luật đọc 11-A: "nghiêng" |θ| > 10°, "thẳng" < 2°. Báo kèm, không vào phán quyết tải.
- Báo kèm: F_max DG0 nx400→nx600 (%), u đỉnh, ứng suất danh nghĩa F/b so ft.

## Phán quyết định trước (theo cg1nmax và cg1nmean, cả hai lưới; cg1 báo cùng ngưỡng)
- **A — "sai lệch lưu nút không đặc thù AT2"**: cg1nmax "lệch" (e < −5 %) ở cả hai lưới (cùng dấu âm như AT2).
- **B — "mô hình có ngưỡng nhất quán miễn nhiễm"**: cg1nmax và cg1nmean đều "khớp" ở cả hai lưới.
- **C — "lẫn"**: mọi trường hợp khác (ghi rõ ca nào lẫn/lệch, xu hướng theo lưới).
Ca không xong (không qua đỉnh): báo, không vào phán quyết. Không viết vào bản thảo.

## Theo dõi
- 10/12: ghi trước.
- 10/12 22:30: hồi quy lần 1 (run 48601783652, gốc 0261b8b): 6/6 ca TRÙNG TỪNG BYTE, khói đúng (w_c 0,00018; H_crit = ft²/2E = 1,2742e-04) → `hoi-quy-1/`. Nhưng main đã nhận mã 12-G (--load surfing) trong lúc chờ → dựng lại nhánh `vong12-E-ft2` trên main mới, hồi quy lần 2 (4 ca, gốc = main 9ea07b0) → `hoi-quy-2/`.
- 11/12 02:30: hồi quy lần 2 (run 48661449241, gốc main 9ea07b0): 4/4 TRÙNG TỪNG BYTE + khói đúng → gộp `--ft` vào main (chỉ 4 dòng thêm). Kích hoạt run 48697809368 (chay-noi-11D.yml, ds=.github/chay-noi-vong12-E.json), 8 ca.
- 11/12 22:00: run 48697809368 chặng 1 hỏng cả 8 ca ngay khi khởi động (ảnh dolfinx:stable lên 0.12, mpirun -n 4 lỗi prte-rmaps alloc-error, EXIT=1, 0 bước) → huỷ run, xoá log hỏng, kích hoạt lại trên main đã ghim dolfinx v0.11.0 (cùng ds, cùng đối số).
- 12/12 05:00: run chạy lại = 48884246775 (chay-noi-11D, dolfinx v0.11.0), đang xếp hàng.
- 15/12: 8/8 ca xong (run 48884246775) → KET-QUA.md, phán quyết C (lẫn).
