# v15 Phần C: tiêu chí khoá trước (viết 01/01/2027, trước mọi ca v15)
Mã: sonvt2-arch/pcfrac-code commit 7f1011d, `code/benchmark_A.py` (không sửa); DOLFINx 0.11.0 (conda-forge).
Chung: AT2, khe hình học, E = 210000, nu = 0.3, Gc = 2.7, tách amor, như các ca v14 của kho công khai.

## C0. Hồi quy (điều kiện để chạy tiếp)
SENT, ell = 0.01, 200x200: DG0 = 768.10 và cực đại nút (cg1nmax) = 638.44 N/mm, lệch <= 0.05 %.

## C1. L2 trong surfing
Giả thuyết: L2 (cg1l2) đạt tốc độ giải phóng năng lượng Gc(1 + h/(2 ell)) như DG0 và điểm cầu phương.
Ca: cg1l2, dg0, quad tại h/ell = 1/2, 1/4, 1/8 (cấu hình vong14-B: 80 bước, hộp mịn 0.46,0.72,0.04);
1/16 chỉ chạy nếu còn giờ, cho cg1l2 và dg0.
Đại lượng: trung bình J/[Gc(1+h/(2 ell))] bước 61-80.
Đạt: |tỉ số - 1| <= 3 % ở mọi lưới đã chạy (từng cách lưu). Đối chứng dg0, quad phải khớp Bảng S24 trong 0.005.

## C2. Tách lưới khỏi phân hoạch cho ghi đè
Giả thuyết: trên một tiến trình, ghi đè vẫn làm nứt nghiêng ở cả ba lưới và độ nghiêng giảm khi mịn dần.
Ca: ell = 0.02, nx = 100, 200, 400 (h/ell = 1/2, 1/4, 1/8), cg1 và dg0, MỘT tiến trình, tải như C0.
Góc theta: quy tắc mục 4.3 (`goc_bien_chung.py`: x >= 0.60, dmin 0.2, cột ell/5, cửa sổ 6 ell, cột "cũ").
Nghiêng nếu |theta - theta_DG0| > 10 độ; thẳng nếu < 3 độ (mục 4.3). Đạt giả thuyết: nghiêng ở cả ba lưới
và |theta| giảm đơn điệu. Tải đỉnh F_max báo kèm, e so với DG0 (không đặt ngưỡng).

## C3. Vì sao A_H đổi dấu trên khe
Ca: ghi đè, ell = 0.01, 200x200, 1 tiến trình, --do-B (như vong11-B), thêm phân tách mỗi bước:
H = H_cot + H_con, H_cot giữ giá trị nút trên đường x = 0.5 (cột mũi), 0 ở nút khác;
A_H = (T_cot - B_cot)/(T+B) + (T_con - B_con)/(T+B).
Giả thuyết: đổi dấu do phần dương của cột mũi mất trọng lượng so với phần âm của các nút còn lại.
Xác định được cơ chế nếu tại bước đổi dấu một trong hai phần giải thích >= 80 % mức thay đổi của A_H
kể từ bước 1 VÀ nghiệm chưa lưu (A_psiU) cho biết nguồn của thay đổi đó; nếu không, ghi "chưa xác định".
Hồi quy: A_H bước 1 = +3.9e-3, đổi dấu ở bước 177 (SI S17).
