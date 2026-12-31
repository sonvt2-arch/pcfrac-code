# TIÊU CHÍ KHÓA TRƯỚC (30/12/2026) — commit trước khi chạy ca kiểm và trước khi tải số liệu đo

## A. Luật chuyển giao (công thức cố định)
Tải đỉnh của một kết cấu nứt kiểu I có khe hình học, mô hình AT2, cách lưu s, lưới h:

    F_luat = kappa_s(h/ell) * F_G / sqrt(1 + c_s(h/ell) * ell * dlnG/da)

F_G: tải Griffith với G_c danh định (từ độ mềm đàn hồi); dlnG/da ở lực không đổi, tại chiều dài khe.
kappa_s: đo trên miếng K (R = 2000 ell, nu = 0,3), `ket_qua/kappa.csv`. c_s: suy từ MỘT kết cấu là SENT Miehe
ell = 0,01 mm (tải DOLFINx đã có ở Bảng 2). Hai hằng số KHÔNG sửa trên tập kiểm.

| h/ell | cách lưu | kappa | c |
|---|---|---|---|
| 0,5 | DG0 | 1,2675 | 3,70 |
| 0,5 | cực đại nút | 1,0925 | 6,05 |
| 0,5 | trung bình nút | 1,2075 | 5,27 |
| 0,25 | DG0 | 1,2025 | 3,30 |
| 0,25 | cực đại nút | 1,0225 | 2,44 |
| 0,25 | trung bình nút | 1,1350 | 3,10 |

Điều kiện áp dụng: x = ell*dlnG/da <= 0,10. Ca ngoài điều kiện vẫn chạy, vẫn báo, không tính đạt/trượt.
Tập kiểm (hình học, nu, trạng thái phẳng chưa có trong bài; mã `code/ketcau.py`, lực lớn nhất, bước tải 0,5 % F_G):

| ca | hình học | W; a; H (mm) | nu | phẳng | ell | h/ell |
|---|---|---|---|---|---|---|
| K1 | CCT | 100; 40; 150 | 0,22 | biến dạng | 0,5 | 0,5 |
| K2 | CCT | 100; 40; 150 | 0,22 | biến dạng | 0,5 | 0,25 |
| K3 | DENT | 50; 20; 75 | 0,36 | ứng suất | 0,4 | 0,5 |
| K4 | TPB | 100; 50; 200 | 0,20 | biến dạng | 1 | 0,5 |
| K5 | TPB | 100; 20; 200 | 0,20 | biến dạng | 1 | 0,25 |
| K6 | CT | 50; 25; 30 | 0,38 | ứng suất | 0,25 | 0,5 |
| K7 | SENT ngàm | 1; 0,2; 0,5 | 0,17 | biến dạng | 0,01 | 0,25 |
| K8 | TPB | 40; 20; 80 | 0,20 | biến dạng | 1 | 0,5 |

Mỗi ca chạy DG0 và cực đại nút; K1, K4, K7 thêm trung bình nút.
ĐẠT khi MỌI ca trong điều kiện có |F_so/F_luat - 1| <= 5 % và sai khác độ lệch e (so DG0 cùng ca) <= 3 điểm %.

## B. Số đo thật
Grégoire, Rojas-Solano, Pijaudier-Cabot (2013), dữ liệu thô CC BY 4.0, doi:10.5281/zenodo.24785838: dầm bê tông
uốn ba điểm, D = 50, 100, 200, 400 mm, nhịp 2,5D, dày 50 mm, khe 0,5D và 0,2D. Dầm không khe không dự báo (mô hình
của bài cần khe). Đại lượng so: MỘT, tải đỉnh trung bình của mỗi nhóm.
Dự báo mù, không chỉnh: E = 37,0 GPa, ft = 3,9 MPa (ép chẻ), f_cm = 42,3 MPa (đo, theo Hobbs và nnk 2021 dẫn lại);
nu = 0,20 (giả định); G_F = 73 f_cm^0,18 = 143,2 N/m (fib MC2010); ell = 27 E G_F/(256 ft^2) = 36,7 mm (AT2, cường
độ kéo); ứng suất phẳng; h = min(ell/n, D/20), n = 2 và 4. Cách lưu DG0 và cực đại nút.
Ngưỡng: DG0 (n = 4) ĐẠT nếu |F_so/F_đo - 1| <= 15 % ở cả 8 nhóm. Câu hỏi thứ hai: chênh giữa hai cách lưu có lớn
hơn hệ số biến động của phép đo không, theo từng nhóm. Báo đủ 8 nhóm, dù đạt hay trượt.

Quy tắc chung: không loại ca nào sau khi thấy kết quả; ca không hội tụ (chạm trần vòng lặp) vẫn báo và ghi dấu.

## C. Khóa thêm lúc 30/12/2026, SAU khi thấy phần B trượt, TRƯỚC khi chạy phần C
Kết quả phần B (giữ nguyên, báo trong bài): DG0 n = 4 cao hơn số đo ở cả 8 nhóm (khoảng 1,8 tới 3,6 lần) → TRƯỢT.
Phần C là hiệu chỉnh một tham số, tách nửa. Với từng cách lưu (DG0, cực đại nút), h = min(ell/2, D/20):
G_c là ẩn duy nhất, ell = 27 E G_c/(256 ft^2) đi theo G_c, E, ft, nu như phần B.
- Nửa chỉnh: bốn nhóm khe 0,5D; G_c cực tiểu tổng bình phương ln(F_so/F_đo). Lưới G_c: 0,010; 0,015; 0,022; 0,033
  N/mm, nội suy ln F theo ln G_c.
- Nửa kiểm: bốn nhóm khe 0,2D, không chỉnh gì thêm. ĐẠT nếu |F_so/F_đo - 1| <= 15 % ở cả bốn nhóm.
- Dự báo ghi trước: hai cách lưu khớp nửa chỉnh và nửa kiểm gần như nhau (sai số RMS của ln chênh dưới 0,03), còn
  G_c hiệu chỉnh của cực đại nút cao hơn của DG0 khoảng (1,2675/1,0925)^2 - 1 = 35 % (chấp nhận 20 tới 50 %).
  Nếu đúng: so với số đo tải KHÔNG phát hiện được lỗi lưu, lỗi nằm trong G_c.
