# Vòng 13-S — tải chu kỳ: trường lịch sử H có thật sự làm việc không? (ghi trước, 11/12/2026)

Điểm yếu cần vá: mọi ca đến nay tăng tải đơn điệu; 12-M cho thấy bỏ max theo thời gian (`--khong-lich-su`) không đổi
F_max (< 0,07 %), tức chưa có ca nào H làm việc. Vòng này đưa vào đường tải chu kỳ.

## Mã (chỉ thêm cờ, mặc định không đổi)
Cờ mới `--duong-tai "UA,UB,NC"` (mặc định tắt): theo đường tải cũ tới điểm lưới tải gần UA nhất (bước i_A), dỡ tuyến tính
về UB trong NC bước, tải lại tuyến tính về u(i_A) trong NC bước, rồi tiếp đường tải cũ tới `--umax`. Trong cửa sổ dỡ/tải
lại, luật dừng "tải < 25 % đỉnh" tạm tắt (nếu không, ca dừng ngay khi dỡ). Không đổi lệnh nào của đường cũ.
Nhánh `vong13-S-duong-tai`; hồi quy `.github/workflows/hoi-quy-duong-tai.yml` (main cũ vs nhánh, 40 bước, dg0 + cg1nmax,
so từng byte loaddisp và H-INVARIANT; khói `--duong-tai` 12 bước). Gộp main CHỈ khi trùng từng byte và khói EXIT=0.

## Ca (SENT khe hình học, AT2, amor, nx200, 1 nhân; args gốc = KB_*_geo_n1 + `--duong-tai`)
Args gốc: `--model AT2 --ell 0.01 --grip clamp --split amor --sharpnotch --E 210000 --nu 0.3 --Gc 2.7 --n1 100 --u1 0.001
--load tension --steps 800 --umax 0.008 --nx 200 --hspace <S> --notch geom --do-B B_<tag> --dung-tip 100`.

Lựa chọn (ghi lý do): sau đỉnh AT2 SENT gãy giật (một bước 0,01 µm từ 100 % xuống ≤ 85 % rồi 0, xem loaddisp KB/M12A),
nên dưới điều khiển chuyển vị KHÔNG có điểm "sau đỉnh một chút" ổn định để dỡ. Thay bằng điểm sát đỉnh của chính sơ đồ:
u_A = u_đỉnh đơn điệu(S) − 0,03 µm (3 bước mịn trước đỉnh, F ≈ 99,5 % đỉnh, vùng hư hỏng đã hình thành d_tip ≈ 0,1–0,16,
a ≈ 3–4ℓ). u_A riêng từng sơ đồ vì đỉnh đơn điệu của chúng khác nhau tới 19 % (4,83–5,94 µm): dùng chung một u_A thì
hoặc DG0 chưa hư hỏng, hoặc cg1nmax đã gãy. UB = 0 (dỡ hết), NC = 50.

| tag | S | cờ thêm | u_A (mm) | đỉnh đơn điệu tham chiếu |
|---|---|---|---|---|
| S13_CY_dg0_geo_n1 | dg0 | `--duong-tai 0.00591,0,50` | 5,91e-3 | 768,10 (KB_dg0) |
| S13_CY_cg1_geo_n1 | cg1 (ghi đè) | `--duong-tai 0.00567,0,50` | 5,67e-3 | 739,42 (KB_cg1, e₀ −3,73 %) |
| S13_CY_cg1nmax_geo_n1 | cg1nmax | `--duong-tai 0.00480,0,50` | 4,80e-3 | 638,44 (e₀ −16,88 %) |
| S13_CY_cg1nmean_geo_n1 | cg1nmean | `--duong-tai 0.00544,0,50` | 5,44e-3 | 714,08 (e₀ −7,03 %) |
| S13_CY_NH_dg0_geo_n1 | dg0 + `--khong-lich-su` | `--duong-tai 0.00591,0,50` | 5,91e-3 | 768,55 (M12A_NH_dg0) |

nx400: bỏ (hàng đợi Actions tắc; một ca nx200 ≈ 1 giờ, nx400 ≈ 6–8 lần). Ghi rõ là giới hạn.

## Đo (không đổi sau khi thấy số)
Từ loaddisp (cột u, F, d_tip = max d phía trước khe, a = Γ − Γ₀):
- F_cyc = max F trên cả đường (bằng `code/tai_khoi_nut.py`); Δ_cyc = F_cyc / F_đơn điệu − 1 (chu kỳ có đổi đỉnh không).
- e_cyc(S) = (F_cyc(S) − F_cyc(dg0)) / F_cyc(dg0); Δe = e_cyc − e₀ (điểm %).
- Phục hồi d khi dỡ: δd = d_tip(u_A, trước dỡ) − d_tip(u = 0); δa tương tự; "liền" nếu δd > 0,01 hoặc δa > 0,1ℓ.
- F tải lại: F(u_A, sau tải lại) / F(u_A, trước dỡ) − 1 (hư hỏng thêm/khác trong chu kỳ); F dư tại u = 0.
- θ 6ℓ bằng `code/measure_kink.py --ell 0.01 --dmin 0.2 --x0 0.60 --ve` (báo kèm).
- Ngưỡng chung: |·| < 2 % khớp, > 5 % lệch, còn lại lẫn.

## Giả thuyết (ghi trước) và dự đoán của tôi từ mã
Giả thuyết đặt hàng: (G1) không lịch sử → d giảm khi dỡ, tải lại sai; (G2) cg1 ghi đè lệch thêm; (G3) cg1nmax/cg1nmean
giữ dấu e như đơn điệu.
Dự đoán từ mã (đặt trước, có thể sai): bài hư hỏng giải bằng VI với cận dưới d ≥ d_cũ (`setVariableBounds`), nên d KHÔNG
thể giảm khi dỡ, kể cả khi H := ψ0+ hiện tại → 0. Khi tải lại tới u_A, bài hư hỏng với H_max cho lại đúng d_cũ, còn với
H = ψ (nhỏ hơn) thì cận dưới giữ d_cũ: hai đường trùng. Vậy dự đoán: G1 SAI (δd = 0, F_cyc NH khớp dg0 < 0,1 %), chu kỳ
không đổi đỉnh mọi sơ đồ (|Δ_cyc| < 0,5 %), G2 sai (cg1 không lệch thêm), G3 đúng.

## Phán quyết theo kết cục
- G1 (ca NH so dg0 chu kỳ): δd_NH ≤ 1e-6 và |F_cyc NH/F_cyc dg0 − 1| < 2 % → "lịch sử thừa khi có ràng buộc d ≥ d_cũ, cả
  dưới tải chu kỳ" (G1 bác bỏ); δd_NH > 0,01 hoặc lệch > 5 % → "lịch sử cần" (G1 đúng); còn lại → lẫn.
- Chu kỳ đổi đỉnh (từng S): |Δ_cyc| < 2 % → không; > 5 % → có; còn lại lẫn.
- G2 (cg1): |Δe_cg1| < 2 → "không lệch thêm" (G2 bác bỏ); > 5 → "lệch thêm"; còn lại lẫn.
- G3 (cg1nmax chính, cg1nmean kèm): e_cyc < 0 và |Δe| < 2 → "giữ dấu và độ lớn"; e_cyc ≤ −5 % và |Δe| ≥ 2 → "giữ dấu,
  độ lớn đổi"; e_cyc > −2 % → "mất"; còn lại lẫn.
- Ca không xong: báo, không vào phán quyết. Giới hạn: kết luận chỉ cho lịch sử dưới cận dưới VI d ≥ d_cũ; một ca "không
  ràng buộc bất thuận nghịch" (cho phép liền thật) là việc khác, không chạy ở vòng này. Không viết vào bản thảo.

## Theo dõi (thêm sau, không đổi nội dung trên)
- 11/12 ~11:20Z: hồi quy `--duong-tai` TRÙNG TỪNG BYTE (dg0, cg1nmax, loaddisp + H-INVARIANT), khói EXIT=0, đường u
  đúng 5→0→5 µm rồi tiếp đường cũ (`hoi-quy/ket-luan.txt`) → gộp nhánh vào main → kích hoạt 5 ca (chay-noi-11D.yml).
- 11/12 21:57Z: run 48772190833 (dispatch trên :stable, chưa có job nào chạy) bị tôi huỷ vì ảnh :stable lên dolfinx 0.12;
  dispatch lại trên main ebf0d9c (ghim dolfinx v0.11.0, cùng phiên bản với các tham chiếu): run 48884108113. Hồi quy
  `--duong-tai` (so cũ/mới trong cùng container) không bị ảnh hưởng.
