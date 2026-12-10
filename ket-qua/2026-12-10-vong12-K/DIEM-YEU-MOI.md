# Vòng 12-K — điểm yếu MỚI của v11 (phản biện red team, 10/12/2026)

Nguồn đã đọc: Manuscript_FEAD.pdf + Supplementary_Material_FEAD.pdf (v11), doc/PHAN-BIEN-v11-2026-12-08.md (16 điểm),
mọi KET-QUA ket-qua/2026-1*-vong1*. Đã loại: 16 điểm cũ; 12-A (Richardson e(h), lưới mịn cục bộ), 12-B (khía tròn), 12-C (SENS),
12-D (tam giác), 12-E (WU), 12-F (nx800 sạch), 12-G (surfing), 12-H (ℓ, h/ℓ), 12-I (split/bước tải/dung sai staggered), 12-J (AT1).

## Phản biện 3 — FE/thuật toán (khó tính)

| # | Điểm yếu mới | Vì sao nặng | Xử lý |
|---|---|---|---|
| N1 | **Kiểm hướng nứt là tầm thường với mọi sơ đồ không phụ thuộc thứ tự**: lưới cấu trúc đối xứng gương qua mặt khe (y = 0,5); DG0, cực đại/TB nút, L2, TB diện tích là toán tử đối xứng → nứt thẳng là hệ quả đối xứng, không phải bằng chứng. "Kiểm đường nứt pass" ở Phát hiện 2 không mang thông tin. Lưới nhiễu chỉ có trên khía hàng nút. | Lõi lập luận "hai lỗi, hai phép kiểm" | **Số: vòng 12-L** — khe hình học trên lưới nhiễu (0,2h, 3 hạt giống), dg0/cg1nmax/cg1nmean (+cg1 1 hạt); đồng thời cho tán xạ e, θ theo hạt giống (bất định mà PB2-3 nói "không cần số") |
| N2 | **Hai cơ chế bất thuận nghịch chồng nhau**: H (max theo thời gian) VÀ ràng buộc d ≥ d_j (VI, §3.3). Với ràng buộc, H chỉ còn là lực dẫn; bài không tách "max theo thời gian khuếch đại độ lệch" (lập luận R3/L2 §6) khỏi "điểm đánh giá không gian". | Cơ chế Phát hiện 2 và R3 | **Số: vòng 12-M** (a) không lịch sử: H := ψ0+ hiện tại, giữ VI; dg0/cg1nmax/cg1nmean nx200 |
| N3 | **Chỉ một sơ đồ staggered (lặp đến hội tụ, trần 200)**; nhiều mã công khai (Miehe 2010 và các mã trong khảo sát S12) dùng staggered một lượt/bước — ở đó vị trí lưu H có thể tác động khác. 12-I chỉ siết dung sai, không đổi sang một lượt. | Phạm vi khuyến nghị "a developer can repeat" | **Số: vòng 12-M** (b) `--maxstagg 1`, dg0/cg1nmax nx200 |
| N4 | **Không có bậc hội tụ cấp toán tử của từng sơ đồ** (gợi ý #1 của phản biện cũ nằm ngoài bảng 16, chưa vòng nào làm): với trường đóng băng (trường đầu khe Williams mode I hoặc trường trơn), sai số ψ0+ lưu so với chính xác theo h cho 7 sơ đồ — cho p quan sát, tách "điểm đánh giá" khỏi "chia sẻ", độc lập staggered. | PB "verification" chuẩn (MMS/order) mà FEAD đòi | **Số rẻ: vòng 12-N** (không giải phase-field) |
| N5 | **Chỉ phần tử bậc một** (Q1; P1 chỉ trên hàng nút, 12-D làm P1 khe). Với chuyển vị Q2/P2 (phổ biến), ε liên tục hơn, khoảng cách nút–điểm cầu phương đổi bậc; Phát hiện 2 có thể yếu/mạnh hẳn. | Tổng quát hoá khuyến nghị | **Số: vòng 12-O** — u bậc 2 (cờ mới), d Q1; dg0/quad/cg1nmax nx200 |
| N6 | **Khẳng định §4.4 "quad tái tạo DG0 trong 0,062 %" sai trên khe**: số đã có (11-D) quad −3,23/−2,17/−1,30 % (nx200/400/800). Tham chiếu bị chọn giữa hai sơ đồ "không người ghi" lệch nhau tới 3,2 % — lớn hơn ngưỡng khớp 2 %. | Tính nhất quán của tham chiếu | Chữ (số có sẵn): sửa §4.4; báo e so cả DG0 và quad |
| N7 | **Ngưỡng 2 %/5 % nhỏ hơn bất định của chính tham chiếu**: DG0 cách F_∞ Richardson (701,32) +9,5/+4,6/+2,2 %; quad–DG0 3,2 %. Phán quyết "khớp |e|<2 %" không phân giải được ở nx200/400. | Diễn giải phán quyết | Chữ: nêu bất định tham chiếu cạnh mỗi e (12-A cho e(h) so F_∞) |
| N8 | **Gc hiệu dụng của AT2 trên lưới không được nhắc** (Bourdin 2008: Gc_eff = Gc(1 + h/(2ℓ)) cho AT2, phần tử bậc một). Độ trôi tải DG0 theo lưới — bài dùng để giải thích "độ lệch hẹp lại vì tham chiếu giảm" — phần lớn là hiệu ứng đã biết này. | Diễn giải Phát hiện 2 | **Tự làm (K2, rẻ)**: xem KET-QUA.md |
| N9 | **Phép tách Amor ở biến dạng phẳng dùng K = λ+µ và lệch 2D**, không phải hạn chế của phép tách 3D (K = λ+2µ/3, ε_zz = 0) dùng ở chạy hex; tổng năng lượng như nhau nhưng phần kéo khác dưới nén → 2D và 3D không cùng mô hình (độ nghiêng đổi dấu trên hex lẫn phép tách). | Nhất quán mô hình 2D/3D | Chữ: nêu rõ lựa chọn + trích dẫn; dấu nghiêng hex đã được giải thích bằng thứ tự ghi (§5.2), nên không cần chạy |
| N10 | **Không có chi phí tính toán**: khuyến nghị "lưu tại điểm cầu phương/phần tử" thiếu số về giá (bộ nhớ, vòng lặp, thời gian) — lý do người viết mã chọn lưu tại nút. | Tính thực dụng (FEAD) | **Tự làm (K1, rẻ)**: xem KET-QUA.md |
| N11 | **Log AT2 in tham số WU thừa** (f_t = 3,5 MPa, w_c, "expected 1,750 MPa", H_crit, "fracture peak confirmed") — người đọc log (tái lập, §3.4) gặp số vô nghĩa với AT2. | Tái lập/uy tín | Chữ: ghi chú README/S19 (không sửa mã đang chạy) |
| N12 | **Hệ số W_d/(Gc·ΔΓ) của chính DG0 = 1,10/1,18** (11-J): tham chiếu tiêu tán hơn Gc 10–18 % (khớp Gc_eff N8); bài không có cân bằng năng lượng cho tham chiếu. | Chất lượng tham chiếu | Chữ: một câu, gộp với N8 |
| N13 | **Sau 11-F/11-G, Phát hiện 2 là hiệu ứng "đánh giá tại nút × điểm kỳ dị đầu khe"** (bỏ 15 nút trong 2h → hết lệch ở nx200). Tiêu đề/tóm tắt "nodal rules lower the peak load" khái quát quá; cần câu: độ hụt sống ở vài nút đầu khe. | Phạm vi kết luận | Chữ (số có sẵn); 12-B (khía tròn) kiểm phía không kỳ dị |

## Phản biện 4 — người dùng mã / ứng dụng
| # | Điểm yếu mới | Xử lý |
|---|---|---|
| N14 | Bộ kiểm 5 bước (§7.1) chưa được chính tác giả chạy "mù" trên một mã khác (vd. mã FEniCS diễn đàn trong S12) — lời hứa "a developer can repeat" chưa có một ví dụ. | Giới hạn/chữ (đã có workflow dien-dan-19720.yml: nếu đã chạy thì trích; không mở vòng mới) |
| N15 | Không nêu điều kiện để Phát hiện 1 xuất hiện ở thư viện khác (thứ tự vòng lặp, ghost cập nhật song song `scatter_forward` ghi đè/insert) — hướng dẫn kiểm cho người viết mã thiếu một dòng "how to tell if your library overwrites". | Chữ |

## Vòng mở (session con)
Xem cuối KET-QUA.md (session id).
