# Lưu nhất quán liên hợp: phát biểu, chứng minh, phản ví dụ
## 0. Giả thiết
AT2, lưới Q1 chữ nhật, hàm dạng phi_i >= 0, tổng bằng 1. psi = eps:C:eps/2 (thuần nhất bậc hai theo u) tính tại điểm q, trọng số W_q > 0. Phương trình hư hại lấy tích phân tại điểm m, trọng số w_m > 0. Cách lưu tuyến tính: H_m = sum_q B_mq psi_q (B = nội suy nút nhân P). g(d) = (1-d)^2 + k_r, k_r > 0. E_s lồi. Chưa xét max theo thời gian và tách kéo/nén (mục 4).
Liên hợp theo cặp tích vô hướng rời rạc <a,b>_w = sum w_m a_m b_m và <a,b>_W = sum W_q a_q b_q:
  (P*g)_q = (1/W_q) sum_m w_m B_mq g_m, nên <g, P psi>_w = <P*g, psi>_W.
Đổi quy tắc cầu phương của một trong hai phương trình là đổi P*.

## 1. Mệnh đề 1 (hệ cũ không có năng lượng, hệ nhất quán có)
Dư cũ: R_u(v) = sum_r w_r g_r sigma_0:eps(v); R_d(e) = sum_m w_m g'_m e_m (P psi)_m + E_s'(d;e).
(a) (R_u, R_d) là gradient của một hàm C^2 khi và chỉ khi d/dd R_u(v;e) = d/du R_d(e;v) với mọi u, d, v, e, tức <g'e, sigma_0:eps(v)> (cầu phương của R_u) = <P*(g'e), sigma_0:eps(v)>_W.
(b) E_P(u,d) = <g(d), P psi(u)>_w + E_s(d) có gradient R_d như trên và R_u(v) = <P*g, sigma_0:eps(v)>_W.
Chứng minh. (a) là điều kiện đối xứng của đạo hàm bậc hai trên miền liên thông đơn (bổ đề Poincaré). (b) lấy đạo hàm E_P = <P*g, psi>_W theo u, với P* không phụ thuộc u. Hết.
Phạm vi: khẳng định nói về chính cặp dư này, không loại trừ một cặp dư khác có cùng nghiệm. P = cI (c khác 1) cũng vi phạm (a) nhưng chỉ là đổi G_c thành G_c/c.
Trường hợp riêng: L2 (khối lượng đầy đủ) và L2 gộp có B đối xứng theo <.,.>_w khi hai phương trình dùng chung cầu phương: P*g là chính phép chiếu ấy áp vào g. DG0 trên chữ nhật: P*g là trung bình phần tử nhưng psi chỉ tính tại tâm, nên hệ nhất quán có kiểu biến dạng đồng hồ cát (độ cứng một điểm); trung bình diện tích cũng vậy. Hai cách này vì thế không thử.

## 2. Mệnh đề 2 (cân bằng năng lượng)
Lặp so le, u cân bằng tại d^j, d^{j+1} cực tiểu <g,H>_w + E_s trên d^j <= d <= 1. Với hệ nhất quán
  Delta(E_P) = W - A + D_T, D_T = sum_j <g^j - g^{j+1}, H^{j+1} - P psi^{j+1}>_w, A >= 0,
và D_T >= 0 với mọi P tuyến tính. Nếu bỏ max theo thời gian thì D_T = 0 và E_P không tăng ở tải cố định.
Chứng minh. Như mục S20, thay psi_0 bằng P psi: bước chuyển vị là dạng toàn phương của đúng năng lượng <P*g, psi>_W; bước hư hại thêm bớt <g,H>. H_i >= (P psi)_i tại nút do phép max, phi_i >= 0 nên H_m >= (P psi)_m; g giảm. Hết.
Với hệ cũ có thêm D_P = sum_j <g^j - g^{j+1}, P psi - psi>, dấu bất kỳ. Với phân tách kéo/nén kiểu lai, D_T mang thêm phần - <Delta g, P psi^->, không dương khi P >= 0. Muốn hệ có năng lượng hoàn toàn thì phải dùng ứng suất P*g sigma^+ + sigma^- (Amor, không lai).

## 3. Mệnh đề 3 (tính dương)
P*g >= 0 với mọi g >= 0 khi và chỉ khi B >= 0. Trung bình nút và L2 gộp đạt, và P*g >= k_r nếu P*1 = 1. L2 đầy đủ không đạt.
Phản ví dụ L2 (1D, lưới đều): hàng gãy có g = 0, hàng kề g = delta^2 (y/h)^2, xa hơn g = delta^2. Tại nút biên hàng gãy, tích phân phi_i g = delta^2 h/12, nhưng nút kế đã đóng góp c_{i+1} h/6 với c_{i+1} gần delta^2, nên c_i < 0: P*g âm đúng ở hàng đã gãy. Nghiệm số của đúng cấu hình này (41 phần tử) cho c_i = -0,077 delta^2 ở cả hai nút hàng gãy. Khi |c_i| > k_r, trong 1D với hai đầu cho chuyển vị, E_P không bị chặn dưới theo u. Trong 2D mã vẫn giải được hệ (điểm yên), nhưng năng lượng có thể tăng ở tải cố định (`kiem.csv`, dòng l2, 2). Vì vậy L2 nhất quán phải cắt g~ = max(P*g,0)+k_r, và bản cắt không còn là gradient của E_P.

## 4. Cực đại nút
H_i = max_e psi_e(x_i), E_max = sum_i G_i(d) max_e psi_e(x_i) + E_s, G_i = tích phân phi_i g >= 0. psi_e lồi theo u, max của các hàm lồi lồi, nên E_max lồi theo u ở d cố định. Dưới vi phân (quy tắc max):
  0 = sum_i G_i sum_e lambda_ie sigma_e(x_i):eps_e(v;x_i), lambda_ie >= 0, sum_e lambda_ie = 1, lambda_ie = 0 nếu e không đạt max.
Tức là cực đại nút nhất quán là một P tuyến tính có trọng số lambda chưa biết, và min_u E_max = max_lambda min_u sum_i G_i sum_e lambda_ie psi_e(x_i) (minimax: lồi theo u, tuyến tính theo lambda trên tập compact).
Phản ví dụ cho "lấy đạo hàm tại MỘT phần tử được chọn": thanh 1D hai phần tử bằng nhau, g = 1, hai đầu cho chuyển vị. Cực tiểu là biến dạng đều, hai phần tử bằng nhau tại nút giữa. Chọn riêng phần tử 1 thì lực hai phần tử là (h/2 + h) eps và (h/2) eps, tỉ số 3:1, không cân bằng; chỉ lambda = (1/2, 1/2) cân bằng. Chỗ hòa không hiếm: cực tiểu đẩy nghiệm về chỗ hòa. Do đó phải giải lambda (mã: cập nhật nhân, báo khe đối ngẫu). Khi argmax đơn trị, công thức "phần tử được chọn" đúng.

## 5. P phải bảo toàn gì
- P 1 = 1: trường đều được giữ.
- P*1 = 1, tức sum_m w_m B_mq = W_q: tổng năng lượng lưu <1, P psi>_w = <1, psi>_W. Đây là điều kiện không thổi phồng tổng lực đẩy. Trung bình nút (trọng số diện tích), L2, L2 gộp đạt; cực đại nút không: trên lưới đều H_mean <= H_max <= 4 H_mean.
- Tỉ lệ: thay P bằng cP (c hằng số) trong hệ cũ thì nghiệm (u, d) thành (u/sqrt(c), d), nên độ dai biểu kiến chia đúng cho c (AT2, mọi split thuần nhất bậc hai). Cực đại nút là trung bình nút nhân hệ số c(x) giữa 1 và 4.
- P*1 = 1 là điều kiện cần để không thổi phồng, KHÔNG đủ để lan truyền đúng G: nó cho tổng đúng nhưng vẫn chuyển năng lượng sang hàng kề. Bù trừ cho trung bình nút ở Bảng S24 (năng lượng mặt 1,72 trừ D 0,43 G_c) là tính chất của nghiệm, không phải định lý.

## 6. Mệnh đề 4 (độ rộng dải, hệ nhất quán, lưu nút P >= 0)
(P*g)_q = k_r khi và chỉ khi d = 1 tại mọi điểm m có B_mq > 0. Với lưu nút, các điểm ấy là mọi phần tử chung nút với phần tử chứa q. Vậy để MỘT hàng mở không còn lực, d = 1 trên BA hàng; trong nửa mô hình đối xứng của pf2d, hai hàng mở cần BỐN hàng.
Năng lượng mặt nhỏ nhất của dải đều theo phương nứt có d = 1 trên m hàng: nửa đường thẳng rời rạc Q1 có ma trận (ell/h)[1,-1;-1,1] + (h/6 ell)[2,1;1,2] mỗi phần tử; loại dần nút cho độ cứng đầu s = sqrt(1 + h^2/(12 ell^2)); cộng khối m h/ell:
  Gamma_m/G_c = sqrt(1 + h^2/(12 ell^2)) + m h/(2 ell).
Hệ có năng lượng nên độ dai khi lan truyền bằng năng lượng dải: lưu nút nhất quán dai hơn DG0 một lượng h/ell bậc nhất. Đây là khóa cứng do chính P*, không phải lỗi cài đặt. Phép suy từ dải sang độ dai dùng xấp xỉ dải đều theo phương nứt.
Hệ quả cho chuẩn hóa: khe trùng đường nút trong mô hình đối xứng mở hai hàng, nên chuẩn đúng là Gamma_2 = 1 + h/ell, không phải 1 + h/(2 ell).

## 7. Luật 1D cho hệ cũ (TC6)
Dải đều theo phương nứt: J_app = tích phân của psi theo d(tích phân hàng (1-g)). Với H = psi luật cho đúng Gamma. Vì hệ tuyến tính theo tỉ lệ, 1D cho J(cực đại) = J(trung bình)/2. Kết quả ở `ket_qua/tien_nghiem.csv`.

## 8. Tính mới (chỉ nguồn đã mở trang, đọc tóm tắt hoặc đoạn trích)
- Toán tử liên hợp và tính đối xứng đã có trong hư hại phi cục bộ: Borino, Failla, Parrinello 2003, doi:10.1016/S0020-7683(03)00144-6 (toán tử tự liên hợp áp cho biến hư hại và lực liên hợp); Comi và Perego (REEF 10/2001, trang 227-242, journals.riverpublishers.com/index.php/EJCM/article/download/2717): hàm trọng số W và liên hợp W*, ma trận tiếp tuyến đối xứng; Nguyen 2008, doi:10.1016/j.ijsolstr.2007.11.001; Jirásek và Rolshoven 2003, doi:10.1016/s0020-7225(03)00027-2, nêu rằng các mô hình dẻo đối xứng, trung bình hai lần, hiện không mô tả được trọn quá trình phá hủy mà không khóa cứng. Nhận xét ấy cùng hướng với mục 6.
- Gần nhất trong nứt khuếch tán: Cheng, Sun, Xu 2026, arXiv:2611.22284 (tiền ấn phẩm): ứng suất kéo nhân với trung bình LIÊN HỢP của đạo hàm thế bão hòa, từ năng lượng kéo lấy trung bình phi cục bộ. Không có trường hư hại riêng, không bàn nơi lưu H. Phải dẫn.
- Lịch sử H mất tính biến phân: Gerasimov và De Lorenzis, arXiv:1811.05334; Bharali và nnk 2023, doi:10.1007/s00466-023-02380-1; Barki và nnk 2025, doi:10.1016/j.engfracmech.2025.111518 (xấp xỉ biến lịch sử; không thấy nói về phép chuyển sang nút trong đoạn đã đọc).
- Trong các kết quả tra không thấy bài nào xem phép LƯU H ở nút là toán tử P và sửa phương trình chuyển vị bằng P*g(d). Tra nhanh bốn truy vấn, không phải tổng quan đầy đủ. Ý P* tự nó không mới; cái có thể nhận là áp cho phép lưu H, Mệnh đề 4 và hệ quả khóa cứng.
