# GHI TRƯỚC (viết trước khi tính) — vòng 11-J: cơ chế tải (#1) và chỉ số ngoài F_max (#14)

Nguồn yêu cầu: PHAN-BIEN-v11-2026-12-08.md (bảng gộp #1, #14). Chỉ hậu xử lý, không chạy mới.

## Dữ liệu có / thiếu (kiểm trước khi tính)
- Điểm kiểm `ket-qua/diem-kiem/ck_*`: mỗi lần chạy chỉ 2 bước CUỐI (sau đỉnh/đã vỡ), và không có lần nào là khe hình học nx200/nx400 1 nhân của 7 sơ đồ (chỉ có nx800 4 nhân, khía hàng nút K_, sp). → **Không lấy được trường H(x,y) hay d(x,y) tại bước trước đỉnh.**
- Hệ quả: **∫H dΩ trên toàn miền và diện tích {d > 0,5} tại bước cố định: THIẾU.** Không tự chạy lại (theo dặn).
- Thay thế có sẵn ở MỌI bước (`B_<tag>/*_buoc.txt`, cùng quy tắc cầu phương của từng sơ đồ): I_H = intH_T + intH_B = ∫H trên hộp R = {0,5 ≤ x ≤ 0,5+4ℓ, |y−0,5| ≤ 4ℓ}. Thay cho diện tích d>0,5: ΔΓ = Γ(d) − Γ₀ (cột crack_extension của loaddisp, độ dài nứt chính quy hóa, đại lượng phase field tự tiêu tán) và d_max.
- 7 sơ đồ, khe hình học, 1 nhân, nx200 (h/ℓ 0,5) và nx400 (0,25): dg0, cg1, cg1l2, cg1avg, cg1nmax, cg1nmean từ `2026-11-17-vong11-A/` (KB_*); quad từ `2026-11-24-vong11-D/` (KD_quad_*; log chỉ khác dòng --hspace).
- Lưu ý độc lập: phân tích 2026-12-08-phan-tich-H đã dùng cùng I_H ở bước 0,8·u_đỉnh(DG0), 6 sơ đồ. Vòng này thêm quad (n = 7) và đổi bước; KHÔNG phải dữ liệu mới độc lập.

## (#1) Định nghĩa và tiêu chí
- Bước tham chiếu u_ref (mỗi lưới): bước tiền đỉnh đầu tiên của DG0 có F ≥ 0,9·F_max(DG0).
- Quy tắc an toàn (định trước): nếu có sơ đồ nào có u_đỉnh riêng ≤ u_ref (đã qua đỉnh), thì bước quyết định đổi thành u_ref' = bước gần nhất 0,9·min_s u_đỉnh(s) (trước đỉnh của mọi sơ đồ); vẫn báo u_ref để tham khảo.
- Đại lượng: I_H(u) tại bước quyết định; phụ: ΔΓ(u), d_max(u).
- ρ = Spearman(−I_H, F_max) trên 7 sơ đồ (giả thuyết: I_H lớn ↔ F_max thấp ⇒ ρ dương).
- Mỗi lưới: ρ ≥ 0,8 "thứ tự khớp"; ρ ≤ 0,5 "không khớp"; còn lại "lẫn".
- Kết luận chung (duy nhất): **khớp** nếu cả hai lưới ≥ 0,8; **không khớp** nếu cả hai ≤ 0,5; khác = **lẫn**.
- Cỡ mẫu: n = 7, ngưỡng một phía α = 0,05 cho Spearman ≈ 0,714; ρ = 0,8 ứng p ≈ 0,03. Hai lưới không độc lập (cùng mã, cùng sơ đồ). ΔΓ, d_max chỉ báo, không quyết.

## (#14) Định nghĩa (từ loaddisp_*.txt: u, F, d_max, ΔΓ)
- K0 (độ cứng trước đỉnh): bình phương tối thiểu qua gốc của F theo u với F ≤ 0,3·F_max, trước đỉnh.
- δ(u) = 1 − F/(K0·u); u_kp = u đầu tiên trước đỉnh có δ ≥ 0,10 (nội suy tuyến tính giữa hai bước); nếu không đạt trước đỉnh: báo "—".
- W = ∫F du trên toàn đường cong đã ghi (hình thang); cận dưới/trên = tổng Riemann phải/trái (vì sụt tải 1–2 bước). W_d = W − ½F_cuối·u_cuối (trừ năng lượng đàn hồi còn lại, giả định dỡ tải tuyến tính về gốc).
- Tỉ số năng lượng: η = W_d/(Gc·ΔΓ_cuối); η_lig = W_d/(Gc·0,5 mm). Gc lấy từ log (w_c = 2Gc/f_t, f_t = 3,5).
- Kỳ vọng định trước (để so, không phải tiêu chí bài): K0 các sơ đồ lệch nhau < 1 % (trước nứt chỉ đàn hồi). Báo ρ_kp = Spearman(u_kp, F_max): ≥ 0,8 "u khởi phát giữ thứ tự F_max", ≤ 0,5 "không", còn lại "lẫn". η chỉ báo (AT2 rời rạc có Gc hiệu dụng > Gc; đường cong dừng khi sụt ≥ 10 % nên có thể chưa vỡ hết: báo F_cuối/F_max).
