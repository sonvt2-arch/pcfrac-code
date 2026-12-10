# Vòng 12-K — phản biện mới (red team) — ghi trước, 10/12/2026

Việc: đọc v11 (Manuscript/SI), doc/PHAN-BIEN-v11-2026-12-08.md, mọi KET-QUA vòng 1x; liệt kê điểm yếu MỚI (ngoài bảng 16 điểm
và ngoài 12-A…12-J) vào `DIEM-YEU-MOI.md`; điểm xử lý bằng chạy số → mở session con (12-L, 12-M, …) hoặc tự làm nếu rẻ.

## Phần tự làm (hậu xử lý, không mô phỏng) — tiêu chí cố định trước khi tính
K1. Chi phí theo cách lưu H (từ log có sẵn, khe hình học, 1 nhân, nx200 và nx400; ket-qua/2026-11-17-vong11-A, 2026-11-24-vong11-D):
    đo (a) tổng vòng staggered tới bước đỉnh, (b) vòng staggered trung bình/bước tới đỉnh, (c) thời gian tường/bước (cả chặng,
    chỉ báo kèm vì máy Actions khác nhau). Phán quyết (cho câu "lưu tại điểm cầu phương không tốn hơn"): nếu (b) của quad và dg0
    nằm trong ±20 % của trung vị các sơ đồ nút → "chi phí tương đương"; nếu quad/dg0 > 1,2× trung vị → "lưu tại phần tử đắt hơn";
    còn lại "rẻ hơn".
K2. Gc hiệu dụng của AT2 trên lưới (Bourdin–Francfort–Marigo 2008: Gc_eff = Gc(1 + h/(4 c_w ℓ)), c_w = 1/2 → 1 + h/(2ℓ)):
    F_corr = F_max / sqrt(1 + h/(2ℓ)) cho DG0 nx200/400/800 (768,10/733,41/716,74). Phán quyết: nếu biên độ F_corr qua 3 lưới
    < 1/3 biên độ F_max thô → "phần lớn độ trôi tải tham chiếu theo lưới là Gc hiệu dụng"; nếu > 2/3 → "không giải thích";
    còn lại "một phần".
