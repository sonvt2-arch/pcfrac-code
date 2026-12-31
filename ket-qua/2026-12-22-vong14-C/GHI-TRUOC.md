# Vòng 14-C — cực đại nút và DG0 có cùng giới hạn không? (ghi trước, 22/12/2026)

Ghi và commit trước mọi số mới của vòng này. Cấu hình: y hệt 12-A (`ket-qua/2026-12-10-vong12-A/GHI-TRUOC.md`),
khe hình học kéo, AT2, ℓ = 0,01, `--nx 400 --refine-tip 0.03 --refine-levels k`, 4 nhân, dolfinx v0.11.0.

## Ca (`.github/chay-noi-vong14-C.json`, workflow `chay-noi-12A.yml` bản trên nhánh này, 28 chặng)
- Mới: k = 4 (h đầu khe 1/6400 = ℓ/64, 804² ≈ 646 nghìn ô): dg0, cg1nmax, cg1nmean.
- Đối chứng mã (mã đã đổi từ sau 12-A): chạy lại k = 1 cả ba cách lưu. Đạt nếu |F_max mới − F_max 12-A| / F_max 12-A
  ≤ 0,01 % (716,76 / 643,97 / 691,34). Không đạt ở cách lưu nào thì điểm k = 4 của cách lưu đó không vào phán quyết
  trước khi tìm ra nguyên nhân.

## Đo
F_max bằng `code/tai_khoi_nut.py`; θ 6ℓ bằng `code/measure_kink.py` (báo kèm). Ca chưa chạy xong: chỉ dùng F_max
đọc từ log nếu sau cực đại F đã tụt dưới 0,9·F_max; chưa tụt thì ca đó không có số.

## Phân tích (`ngoai_suy_14C.py`)
e_k = (F_cách lưu,k − F_DG0,k)/F_DG0,k; k = 0 là nx400 đều; h_k = (1/400)/2^k.
- Giới hạn DG0, F_D∞: Richardson bậc tự do trên k = 2, 3, 4 (dùng được nếu 0,5 ≤ p ≤ 4) và bậc cố định 1 trên
  k = 3, 4. Khoảng của F_D∞ là [min, max] của các giá trị dùng được.
- Giới hạn cực đại nút (và trung bình nút), F = F∞ + C·h^p:
  (a) p = 0,5 cố định: trên k = 3, 4 (khớp đúng) và trên k = 2, 3, 4 (bình phương tối thiểu);
  (b) p = 1 cố định: như trên;
  (c) p tự do trên k = 2, 3, 4; vào khoảng nếu 0,15 ≤ p ≤ 2, ngoài đó ghi "không áp dụng".
- Δ∞ = (F∞ − F_D∞)/F_D∞. Khoảng của Δ∞ = [min, max] trên mọi khớp (a)–(c) và hai đầu khoảng F_D∞.
  Đây là khoảng giữa các mô hình, không phải khoảng tin cậy thống kê.
- Báo kèm: bậc địa phương log2(ΔF trước / ΔF sau), và p tự do bình phương tối thiểu trên k = 1…4 (chỉ mô tả).

## Phán quyết (cho cg1nmax; cg1nmean báo kèm theo cùng quy tắc)
1. **CÙNG GIỚI HẠN (trong 2 %)**: |e_k| giảm đơn điệu k = 0…4 và cả khoảng Δ∞ nằm trong [−2 %; +2 %].
2. **KHÁC GIỚI HẠN**: cả khoảng Δ∞ nằm dưới −2 % hoặc trên +2 %; hoặc |e_4| > 2 % và |e_3| − |e_4| < 0,5 điểm
   (độ hụt đứng lại).
3. Còn lại: **CHƯA PHÂN ĐỊNH**. Ghi thêm "không trái với cùng giới hạn" nếu khoảng Δ∞ chứa 0 và |e_k| giảm đơn điệu.
Báo riêng, không thay phán quyết: |e_4| < 2 % hay không (khớp DG0 ngay trên lưới ℓ/64).

## Dự đoán
Bậc quan sát giữ quanh 0,27–0,5 thì e_4 của cực đại nút ≈ −2,0 đến −3,0 %. Khoảng Δ∞ nhiều khả năng rộng hơn
±2 % (khớp p tự do bậc thấp đẩy giới hạn lên trên DG0), tức phán quyết 3 là kết quả dễ gặp nhất.

## Bổ sung quy trình (27/12; khi mới có F_max của cg1nmax k = 4, chưa có của dg0 và cg1nmean; không đổi ngưỡng, phán quyết)
Quanh đỉnh ở k = 4 một bước cần tới 200 vòng staggered, có thể dài hơn một chặng 320 phút, mà điểm kiểm chỉ ghi khi
xong bước. Thêm `--ckpt-mid 10` (ghi d, H, số vòng giữa bước; không cờ thì mã không đổi đường chạy) và chạy nối dg0,
cg1nmean từ điểm kiểm mới nhất của run 51028268503 (`.github/chay-noi-vong14-C-noi.json`, `tu_run`, ra `noi/`).
Cùng 4 nhân, dung sai, trần 200 vòng. Kiểm diểm kiểm: ca `L14C_KTmid_dg0_k1` chạy k = 1 từ đầu, tự dừng giữa bước
547 (đỉnh, vòng 60) và 548 (vòng 100) rồi chạy tiếp; đạt nếu F_max lệch bản chạy liền (`loaddisp_L14C_dg0_k1.txt`)
không quá 1e-9 tương đối và số vòng từng bước trùng. Không đạt thì số từ chuỗi `noi/` không dùng. Nếu chuỗi cũ tự qua
đỉnh trước, dùng chuỗi cũ và đối chiếu F các bước chung giữa hai chuỗi.
