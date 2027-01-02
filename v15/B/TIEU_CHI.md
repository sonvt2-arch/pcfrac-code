# Phần B: tiêu chí khóa trước (commit trước khi chạy ca nào)

Mã: `v14/code/pf2d.py` (AT2, DG0/cực đại nút/trung bình nút/điểm cầu phương/L2), bản sao trong `code/`. E = 1000, G_c = 1 (SENT: E = 210000, G_c = 2,7).
Đã biết trước khi khóa: mọi số v14 (tap_kiem, Grégoire, Bảng 2, Bảng S29), kể cả kappa d = 1 của DG0 và cực đại nút tới h/ell = 1/16.

## B1. Quy tắc hụt bằng nhau trên ca mới
| ca | hình học | W; a; H | nu | phẳng | ell | dây chằng/ell |
|---|---|---|---|---|---|---|
| N1 | CCT, khe ngắn | 80; 16; 80 | 0,30 | biến dạng | 0,5 | 128 |
| N2 | DENT, khe sâu | 60; 36; 60 | 0,25 | ứng suất | 0,5 | 48 |
| N3 | SENT ngàm, khe sâu | 1; 0,7; 1 | 0,25 | biến dạng | 0,01 | 30 |
| N4 | TPB, nhịp/cao = 6 | 100; 30; 300 | 0,20 | biến dạng | 1 | 70 |
| N5 | CT lớn | 80; 32; 48 | 0,30 | ứng suất | 0,5 | 96 |

h/ell = 1/2, 1/4, 1/8; DG0, cực đại nút, trung bình nút. e = F_so/F_DG0 - 1 (cùng ca, cùng lưới).
e của SENT (Bảng 2), cực đại nút: -16,88; -13,76; -10,14. Trung bình nút: -7,03; -5,33; -3,55.
ĐẠT khi cả 15 cặp ca-lưới của cực đại nút có |e - e_SENT| <= 3,0 điểm %. Trung bình nút: báo cùng ngưỡng, là tiêu chí phụ.

## B2. Luật chuyển giao Eq. (6) ở h/ell = 1/8
kappa (Bảng S29, mặt tự do, nu = 0,3): DG0 1,1750; cực đại nút 1,0425; trung bình nút 1,1275.
c giải từ SENT ell = 0,01 (F_G = 645,36; x = 0,0363; F = 716,74; 644,04; 691,33): c = ((kappa F_G/F)^2 - 1)/x, cho 3,29; 2,51; 2,97.
Ca: N1–N5 ở h/ell = 1/8. Điều kiện x = ell dlnG/da <= 0,10 (ngoài điều kiện: báo, không tính).
ĐẠT khi mọi ca trong điều kiện có |F_so/F_luật - 1| <= 5 % và |e_so - e_luật| <= 3 điểm %, với DG0 và cực đại nút (như v14); trung bình nút báo riêng.
Ở h/ell = 1/2, 1/4 báo luật với hằng số v14 như số phụ, không tính vào đạt/trượt.

## B3. Bảng S29, d = 1 trên mặt khe
Chạy `mieng_K.py` (R = 2000 ell, dK = 0,0025, nu = 0,3): điểm cầu phương, L2, trung bình nút ở h/ell = 1/2…1/16 (ô 1/4 đã có của hai cách đầu giữ nguyên); DG0 và cực đại nút thêm 1/32.
Cột chuẩn hóa k2n = kappa^2/(1 + h/(2 ell)).
Q1: k2n của cực đại nút < 1 ở MỌI lưới (2…32) → có/không.
Q2: DG0 tiến về 1: ĐẠT nếu |k2n - 1| không tăng khi mịn dần từ 1/8 và |k2n(1/32) - 1| <= 0,02.

## B4. AT1
Thêm AT1 vào bản sao pf2d (phương trình d tuyến tính, tập tích cực đối ngẫu). AT2 phải cho lại số v14 (kiểm K1 DG0, cực đại nút, lệch <= 0,05 %).
SENT AT1 bằng pf2d phải cho e trong 1,0 điểm % so với DOLFINx (-21,91; -17,41 ở 1/2, 1/4); trượt thì B4 không dùng được.
Ca: N1, N4 ở h/ell = 1/2, 1/4, 1/8; so với SENT AT1 (pf2d) cùng lưới. ĐẠT khi mọi |e - e_SENT| <= 3,0 điểm %.

Quy tắc chung: không loại ca sau khi thấy kết quả; ca chạm trần 1000 vòng vẫn báo, ghi dấu.
