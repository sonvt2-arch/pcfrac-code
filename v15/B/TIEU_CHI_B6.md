# B6: "mục ứng dụng", tiêu chí khóa trước (trần 6 giờ máy)
Mã: `code/pf2d.py`, `code/ketcau.py` (bản đã sửa CT). AT2. F tỉ lệ căn(G_c) khi E, ell cố định.

## E1. Dầm Grégoire, G_c và ell độc lập
**KHÔNG phải phép thử mù**: v14 và session mẹ đã thấy cả 8 tải đo; session mẹ đã thử Eq. (6) (lệch lớn nhất 11 %, kappa^2 G_c = 0,030 N/mm, c ell = 20 mm).
Ứng suất phẳng, E = 37 GPa, nu = 0,2; D = 50, 100, 200, 400; nhịp 2,5D; tải = trung bình nhóm (F/b, `v14/ket_qua/gregoire_do.csv`); không dùng dầm không khe.
DG0 và cực đại nút riêng. h = ell/4. Lưới ell = 2; 3; 4,5; 6,5; 9 mm; cực tiểu ở biên thì thêm một điểm cách biên hệ số 1,45, tối đa hai lần.
Khớp chỉ 4 nhóm khe 0,5D: cực tiểu tổng bình phương ln(F_so/F_đo) theo (G_c, ell); ln F nội suy PCHIP theo ln ell. Sau đó chạy thẳng tại ell khớp.
ĐẠT (cho từng cách lưu): cả 4 nhóm khe 0,2D có |F_so/F_đo - 1| <= 15 %, không chỉnh gì thêm. Kiểm lưới: h = ell/8 tại nghiệm, báo độ đổi (không chỉnh lại).
Báo: tỉ số G_c(cực đại nút)/G_c(DG0) so với (kappa_DG0/kappa_nmax)^2 mặt tự do, h = ell/4: nu = 0,2 cho 1,337; nu = 0,3 cho 1,383.

## E2. Phép thử mù trên bộ số đo khác
Tìm tối đa 30 phút. Nhận bộ ĐẦU TIÊN thỏa: giòn hoặc bê tông; kiểu I có khía; >= 2 kích thước hoặc >= 2 chiều sâu khía; tải đỉnh là số trong bảng hoặc tệp (không đọc hình); mở được nguồn và DOI; ưu tiên CC BY; có E (hoặc tính được từ nguồn).
Chia: >= 2 chiều sâu khía thì khớp trên chiều sâu lớn nhất (mọi kích thước), dự báo phần còn lại; chỉ một chiều sâu thì khớp trên kích thước nhỏ nhất và lớn nhất, dự báo các cỡ giữa; chỉ 2 cỡ thì khớp cỡ nhỏ, dự báo cỡ lớn (khi đó ell không xác định được thì báo là không làm được).
Khớp như E1 (lưới ell theo tỉ lệ kích thước: ell/D_min = 0,03; 0,06; 0,12; 0,24). Commit dự báo TRƯỚC khi chạy đối chiếu. Giới hạn: người chạy đã nhìn thấy bảng nguồn khi chép số khớp; quy trình khớp tất định.
ĐẠT: mọi nhóm dự báo trong 15 %. Không tìm được thì ghi không có.

## E3. SENT đúng ell, h của các bài ở Bảng S18
pf2d, khe hình học, tách thể tích - lệch lai, biến dạng phẳng, E = 210 GPa, nu = 0,3, G_c = 2,7, DG0 và cực đại nút.
Ani: ell 0,015, h = ell/2. Yu: ell 0,015, h không ghi: ell/2 và ell/4. Zhang: ell 0,0075, lưới thích nghi: ell/2 và ell/4. Kristensen: ell 0,024, h = ell/6.
Công bố: 0,6936; 0,755; 0,73; 0,68 kN (dày 1 mm). "Gần cách lưu nào" = |ln| nhỏ hơn; không phân biệt được nếu hai cách lưu chênh nhau dưới 0,02 kN (hai lần sai số đọc hình). Split khác (Ani không tách; Yu phổ; Zhang phổ và thể tích - lệch; Kristensen không ghi) nên chỉ mô tả, không đạt/trượt.

## Bổ sung E2 (khóa trước khi chạy E2, sau khi đã thấy bảng nguồn)
Bộ được nhận (bộ đầu tiên trong tìm kiếm có bảng số đọc được): Hoover, Bažant, Vorel, Wan-Wendner, Hubler (2013), Eng. Fract. Mech. 114:92, doi:10.1016/j.engfracmech.2013.08.007 (bản PDF tác giả: civil.northwestern.edu/people/bazant/PDFs/Papers/524.pdf). Không phải giấy phép mở: kho chỉ giữ trị trung bình cần dùng (`ket_qua/b6_hoover_so.csv`).
- E = 41,24 GPa, nu = 0,172 (Bảng 3); dầm uốn ba điểm, D = 40, 93, 215, 500 mm, nhịp 2,176 D; khe a/D = 0,3; 0,15; 0,075; 0,025 (chỉ D = 215, 500). Không dùng dầm không khe.
- Số đo: r_N trung bình mỗi nhóm (Bảng 6, đã gồm trọng lượng bản thân; bỏ mẫu tác giả đánh dấu nghi ngờ), đổi về F/b = r_N · 2 D^2/(3 S) = r_N D/3,264.
- Mô hình ứng suất phẳng. Khớp (G_c, ell) trên a/D = 0,3 (4 cỡ); dự báo 10 nhóm còn lại. ell = 1,2; 2,4; 4,8; 9,6 mm; h = ell/4; biên lưới xử lý như E1.
- ĐẠT (từng cách lưu): cả 10 nhóm trong 15 %.
