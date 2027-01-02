# Kết quả phần A
Kết luận: P*g(d) cho hệ có năng lượng, nhưng KHÔNG chữa được cách lưu nút. Nó làm độ dai thừa (khóa cứng). Chứng minh: `LY_THUYET.md`.

| Tiêu chí | Kết quả |
|---|---|
| TC1 đạo hàm | Đạt: đạo hàm lệch ≤ 2e-9; bất đối xứng nhất quán ≤ 5e-11, cũ 0,006–0,65 |
| TC2 năng lượng | Đạt cho trung bình nút, L2 thô, L2 gộp (≤ 1e-13). Trượt cho cực đại nút (D = 1,5% công) và L2 cắt |
| TC3 chữa được | Trượt: trung bình nút, cực đại nút, L2 gộp. L2 cắt đạt, nhưng L2 cũ cũng đạt sẵn |
| TC4 công thức dải ≤ 5% | Đạt: DG0 (hồi cứu), điểm cầu phương, L2 cắt. Trượt: trung bình nút, L2 gộp (tới −13%), cực đại nút (tới −7%) |
| TC5 khóa cứng | Có, giảm khoảng bậc một theo h |
| TC6 luật 1D hệ cũ | Trượt: cực đại nút thấp hơn 24–46%; trung bình nút −7 đến −11%; DG0 trong 5% |

Lệch so với điểm cầu phương (%), h/ℓ = 1/2; 1/4; 1/8:

| Cách lưu | κ², d = 1, cũ | κ², d = 1, nhất quán | F_max SENT, cũ | F_max SENT, nhất quán |
|---|---|---|---|---|
| Trung bình nút | −0,4; −1,3; −0,9 | +20,4; +11,6; +5,7 | −4,6; −3,2; −2,2 | +1,9; +2,0; +0,8 |
| Cực đại nút | −18,5; −19,7; −15,8 | +28,3; +17,4; +8,7 | −14,4; −12,0; −8,9 | +7,3; +1,1; +0,4 |
| L2 (cắt) | +0,4; −0,5; −0,5 | −1,2; −1,3; −0,9 | −0,8; −0,4; 0,0 | −0,8; −0,4; 0,0 |

Từ h/ℓ = 1/4, tải SENT của cực đại nút nhất quán đúng (1,1%), song κ² (d = 1) vẫn sai 9–17%.

Cơ chế: P*g chỉ bằng 0 khi d = 1 trên mọi phần tử chung nút với hàng gãy, nên dải rộng thêm một hàng mỗi phía. L2 đầy đủ: P*g âm ở hàng gãy (tới −0,0185).

**Cần sửa ở bài và Phần B:** pf2d đối xứng mở HAI hàng, nên chuẩn là 1 + h/ℓ, không phải 1 + h/(2ℓ). Với chuẩn sqrt(1+h²/(12ℓ²)) + h/ℓ, κ² (d = 1) của DG0 và điểm cầu phương lệch −4,7 đến −0,2%.

Chi phí: trung bình nút bớt 20–35% số vòng; cực đại nút có một ca (1/8, mặt tự do) chạm trần 1000 vòng.

Câu đề nghị:
> Applying the adjoint of the storage operator to g(d) in the displacement equation restores a discrete energy, but for nodal storage it widens the fully damaged band by one element row on each side. The apparent toughness then exceeds that of quadrature-point storage by 20% to 28% at h = ℓ/2 and by 6% to 9% at h = ℓ/8. Variational consistency alone therefore does not remove the storage error.

Tính mới: toán tử liên hợp đã có trong hư hại phi cục bộ (doi:10.1016/S0020-7683(03)00144-6); gần nhất là arXiv:2611.22284, phải dẫn. Bốn truy vấn không thấy ai áp cho lưu H.

Giới hạn: nửa mô hình mode I, Q1, AT2, split lai; P* chỉ áp ở vùng lưới đều; κ² phân giải khoảng 0,5%. L2 thô không hỏng như dự báo (κ² +11,6% ở 1/8). Phép đo bất đối xứng đầu tiên (2,4e-10) vướng làm tròn.
