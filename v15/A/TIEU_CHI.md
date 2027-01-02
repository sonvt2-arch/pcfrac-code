# Phần A: TIÊU CHÍ KHÓA TRƯỚC (commit trước khi viết mã và chạy; không sửa sau đó)
## Ký hiệu
Điểm tính psi: q, trọng số W_q. Điểm cầu phương phương trình hư hại: m, trọng số w_m. H_m = sum_q B_mq psi_q (B gồm P và nội suy nút).
Liên hợp theo tích vô hướng rời rạc: g~_q = (1/W_q) sum_m w_m B_mq g_m = (P*g)_q. "Cũ": ứng suất g(d)sigma0. "Nhất quán": ứng suất g~_q sigma0 tại q, trọng số W_q.
Cách lưu: `nmean` (trung bình nút), `l2`, `nmax` (cực đại nút), thêm `lump` (L2 khối lượng gộp, H_i = ∫phi_i psi/∫phi_i; tự liên hợp, không đổi quy tắc cầu phương nên tách sạch tác dụng của P*). Đối chứng `dg0`, `quad`.
## Giả thuyết và dự báo viết trước
- GT1. Hệ cũ không đối xứng đạo hàm chéo; hệ nhất quán (split tắt, hoặc split năng lượng) là gradient của E_P.
- GT2. Nhất quán + H = P psi hiện thời + không split: năng lượng không tăng trong vòng lặp ở tải cố định. Có max theo thời gian: số hạng còn lại >= 0 khi P >= 0.
- GT3. L2 nhất quán: P*g = chiếu L2 của g, ÂM được ở hàng đã gãy, nên độ cứng có thể không xác định dương. Chạy bản thô (ca d = 1) và bản cắt `l2` với g~ = max(P*g, 0) + k_r. Dự báo: bản thô hỏng.
- GT4 (độ rộng dải). Để hàng phần tử mang khe mở có g~ = 0 với lưu nút P >= 0, g phải bằng 0 trên mọi phần tử chạm hàng ấy. Năng lượng dải 1D rời rạc, d = 1 trên m hàng, hai bên tắt dần trên lưới Q1:
  Gamma_m / G_c = sqrt(1 + h^2/(12 ell^2)) + m h/(2 ell).
  Nửa mô hình đối xứng của pf2d: m = 2 cho dg0, quad, l2 cắt; m = 4 cho nmean, nmax, lump nhất quán. (Mô hình đầy đủ, khe nằm trong một hàng: 1 và 3.)
  Dự báo kappa^2 (d = 1) ở h/ell = 1/2, 1/4, 1/8: m = 2: 1,510; 1,253; 1,126. m = 4: 2,010; 1,503; 1,251. Tức là nhất quán KHÔNG chữa được nmean/nmax trên lưới thô mà làm chúng dai hơn (khóa cứng).
## Ca
- Mũi nứt kappa: nu = 0,3, R = 2000 ell, dK = 0,0025, tol 1e-5, trần 1000 vòng; khe d = 1 và mặt tự do; h/ell = 1/2, 1/4, 1/8; nmean, l2, nmax, lump: cũ và nhất quán; dg0, quad đối chứng. Số cũ đã có trong v14/ket_qua/kappa.csv dùng lại, chạy lại một ca để hồi quy (phải trùng kappa).
- SENT: ell = 0,01 mm, khe tự do, cùng lưới và cách lưu.
- Vùng dùng P*: phần tử thuộc vùng lưới đều quanh mũi; ngoài vùng giữ cầu phương chuẩn (d gần 0). nmax: giải đối ngẫu, trọng số lambda của các phần tử quanh nút, cập nhật nhân; báo khe đối ngẫu.
## Ngưỡng
- TC1 đạo hàm: sai phân trung tâm của E_P khớp dư hai phương trình <= 1e-6 tương đối; bất đối xứng chéo: nhất quán <= 1e-10, cũ > 1e-3.
- TC2 năng lượng: dư cân bằng (gồm số hạng lưu trữ) <= 1e-9 công ngoài; không max, không split: số hạng lưu trữ do P <= 1e-12 ở hệ nhất quán, khác 0 ở hệ cũ.
- TC3 "chữa được" (từng cách lưu): |kappa^2/kappa^2_quad - 1| <= 3 % ở CẢ ba lưới và cả hai kiểu mặt khe, và |F_max/F_quad - 1| <= 3 % ở SENT cả ba lưới. Một ca vượt là trượt.
- TC4 công thức dải: |kappa^2/Gamma_m - 1| <= 5 % ở mọi lưới, khe d = 1, với m như GT4 (dg0 đã có số từ trước: kiểm hồi cứu, ghi rõ).
- TC5 khóa cứng: gọi là có khi kappa^2 nhất quán / kappa^2_quad > 1,03; báo bậc theo h. Ghi chi phí: số vòng, số lần phân rã, giây.
- TC6 tiên nghiệm cho hệ CŨ (không tham số): luật lực kéo - độ mở của dải 1D. Một hàng cao h mở, psi = E' eps^2/2 đều trong hàng, bằng 0 ở hàng khác; nút của hàng nhận theta psi (nmean theta = 1/2, nmax theta = 1; nửa mô hình đối xứng hai hàng: nút giữa theta = 1, nút biên 1/2 hoặc 1); H nội suy tuyến tính về 0; giải d 1D trên lưới Q1; J_app = ∫ psi d(∫_hàng (1 - g)). So J_app/(1 + h/(2 ell)) với Bảng S24 và J_app đối xứng với kappa^2 (d = 1) Bảng S29. Đạt: mọi mục nmean, nmax lệch <= 10 %. Lệch thì báo trượt, không chỉnh công thức.
Quy tắc: ca chạm trần, không hội tụ hay hỏng vẫn báo. Không thêm ca sau khi thấy kết quả; chẩn đoán thêm (nếu có) ghi rõ là hồi cứu.
