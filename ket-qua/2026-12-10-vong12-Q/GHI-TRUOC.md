# Vòng 12-Q — bộ kiểm 5 bước (§7.1) chạy "mù" trên hai mã công khai (ghi trước, 10/12/2026)

Mục đích: N14 (DIEM-YEU-MOI 12-K) và vá một phần giới hạn "chỉ một mã" (§7.3). Áp đúng năm bước §7.1 v11
lên hai mã phase-field DOLFINx công khai của khảo sát S12 (Bảng S11), ghi: bước nào làm được như bài mô tả,
công sức/thời gian, phát hiện về nơi lưu H, và độ hụt tải của sơ đồ gốc so với DG0 trong CHÍNH mã đó.
Không sửa `code/benchmark_A.py`. Mã ngoài nằm trong `ma-ngoai/` của vòng này. Không viết vào bản thảo.
Commit gốc pcfrac-code khi ghi trước: ac6833a.

## Mã chọn (theo khuyến nghị đề: ưu tiên mã lưu H tại nút + mã có trong workflow dien-dan-19720)

| Mã | S11 | Nguồn/phiên bản | Giấy phép | Lưu H (đọc mã) |
|---|---|---|---|---|
| M1 | #1, lớp (a) | Diễn đàn FEniCS #19720/8 (Zylora126), bản port DOLFINx 0.11 + giải u bằng LU: `forum-code/19720/port_lu.py` (commit ac6833a) | mã đăng công khai trên diễn đàn, không ghi giấy phép; dùng cho nghiên cứu, ghi nguồn (như vòng 2026-10-28) | H trên P1; ψ0+ (phép tách phổ) `interpolate` vào P1 (mỗi ô ghi giá trị tại đỉnh của nó → người ghi cuối, phụ thuộc thứ tự), rồi H = max(H, ψ) tại nút |
| M2 | #3, lớp (b) | PhaseFieldX 0.4.1 (Castillón; JOSS doi:10.21105/joss.07307), wheel PyPI `phasefieldx-0.4.1-py3-none-any.whl` sha256 4befa719ae8c9122…; chép nguyên vào `ma-ngoai/pfx/phasefieldx/` | MIT (kèm `LICENSE`, `AUTHORS.rst`) | H trên không gian của Φ (Lagrange bậc 1); ψ0+ (Amor, `deviatoric`, K = λ+μ ở 2D) chiếu L2 lên P1/Q1 (KSP bcgs+bjacobi, dung sai mặc định), rồi H = max(V_c, V_n) tại nút (`irreversibility="miehe"`) |

## Bài toán (bước i: khe hình học) — áp vào từng mã

Tấm đơn vị [0,1]², khe hình học y = 0,5, x < 0,5 (nút nhân đôi như `_geom_build` của benchmark_A, bản sao y + 1e-8),
lưới có cấu trúc nx × nx (nx = 200 và 400; h = 1/nx), kéo: đáy u_y = 0, đỉnh u_y = u.
- M1: GIỮ mô hình của mã (E = 210 kN/mm², ν = 0,3, Gc = 2,7e-3 kN/mm, ℓ = 0,015, phép tách phổ, k = 1e-6, đáy ngàm cả
  u_x, u_y, đỉnh chỉ u_y, staggered ≤ 15 vòng dung sai 1e-6, tải hai chặng 1e-5 tới 5e-3 rồi 1e-6 tới 7e-3).
  Lưới: tam giác P1 có cấu trúc, đường chéo đối xứng gương qua y = 0,5 (đúng ý tác giả: lưới đối xứng gương).
  Thay đổi: (1) hàm sinh lưới → lưới khe; (2) bỏ khởi tạo vết nứt φ = 1, H = 1e10 trên y = 0,5 (khe hình học, bước i);
  (3) facet_tags dựng bằng locate_entities_boundary; (4) dừng khi đã qua đỉnh và F < 0,2 F_max (rút ngắn đuôi);
  (5) biến môi trường H_MODE = goc | dg0 (dg0 = đúng các dòng "# FIX:" của `forum-code/19720/fixed_lu.py`:
  H trên DG0, ψ0+ tại tâm ô). Mỗi thay đổi đánh dấu "# 12Q:" trong `ma-ngoai/forum19720/slit_forum.py`.
- M2: driver `ma-ngoai/pfx/chay_pfx.py` (phía người dùng) dựng đúng bài benchmark của bài: Q1, AT2 (`quadratic`, case AT2
  cố định trong solver), Amor (`anisotropic` + `deviatoric`), biến dạng phẳng, E = 210000 MPa, ν = 0,3, Gc = 2,7 N/mm,
  ℓ = 0,01, ngàm u_x = 0 đáy và đỉnh, Δu = 1e-5 đều (như benchmark: 800 bước tới 0,008), k = 0,
  staggered của thư viện (tol 1e-8, tối thiểu 2) với trần 200 vòng; dừng (ngoại lệ trong hàm cập nhật biên của driver)
  khi đã qua đỉnh và F < 0,2 F_max.
  Sửa thư viện (đánh dấu "# 12Q:" trong `solver_history.py`): biến môi trường PFX_H = goc | dg0 (dg0: H, V_c, V_n trên DG0,
  ψ0+ nội suy tại tâm ô thay cho `project`); ghi Φ cuối ra XDMF và tải từng bước; sửa tương thích DOLFINx 0.11 nếu chạy
  khói báo lỗi (ghi từng dòng).

## Ca (bước ii, v) — workflow `.github/workflows/vong12-Q.yml`, danh sách `.github/vong12-Q.json`
M1: goc/dg0 × nx200 (1 nhân), nx400 (4 nhân). M2: goc/dg0 × nx200, nx400 (1 nhân: phản lực của thư viện chỉ tính khi 1 tiến trình).
Tổng 8 ca, một lần chạy; trước đó MỘT lần chạy khói (`.github/vong12-Q-khoi.json`, nx40, 5 bước) để bắt lỗi API.
Không có điểm kiểm: ca bị cắt ở 330 phút báo F_max chỉ khi đã thấy tải rơi < 0,5 F_max sau đỉnh; không thì "không xong".

## Đo (không đổi sau khi thấy số)
- F_max: cực đại của cột tải (M1: N, chiều dày đơn vị; M2: N/mm). θ: `code/measure_kink.py --dmin 0.2 --x0 0.60 --ve`
  trên Φ cuối, `--ell` = ℓ của mã (M1 0,015; M2 0,01).
- Bước iii: Δθ = θ_goc − θ_dg0; |Δθ| > 10° nghiêng, < 3° thẳng, còn lại lẫn.
- Bước iv: e = (F_goc − F_dg0)/F_dg0 cùng mã cùng lưới; |e| < 2 % khớp, > 5 % lệch, còn lại lẫn.
- Bước v: lặp ở nx400; báo cả độ trôi của tham chiếu F_dg0(nx400)/F_dg0(nx200) − 1.
- Phụ: M2-dg0 so DG0 của benchmark_A (768,10 / 733,41 N/mm): |chênh| < 2 % = "tham chiếu tái lập qua mã khác".
- Ghi kèm mỗi bước: làm được như §7.1 mô tả không (có/có với sửa/không), công sức (dòng mã đổi, giờ làm), thời gian chạy.

## Kỳ vọng (ghi trước, để đối chiếu)
- M1 (ghi đè, lớp (a)): Phát hiện 1 dự báo nứt nghiêng ở goc (|Δθ| > 10°) trên cả hai lưới, dg0 thẳng; tải: |e| ≤ 5 %.
  (Mô hình khác bài: phép tách phổ, biên khác, tam giác — nên dự báo có thể không chuyển được; ghi trung thực.)
- M2 (chiếu L2 + max nút, lớp (b)): thẳng (|Δθ| < 3°), e âm, gần số chiếu L2 của bài (−3,92 % nx200, −2,48 % nx400).
- M2-dg0 tái lập 768,10/733,41 trong 2 %.

## Phán quyết (định trước)
- "Bộ kiểm dùng được cho người khác": cả năm bước thực hiện được trên ≥ 1 mã mà không sửa phép tính của sơ đồ gốc
  (chỉ thêm biến thể DG0, lưới khe, đầu ra), và mỗi ca cho được θ và F_max.
- "Phát hiện 1 lặp lại trên mã thứ hai": M1 goc |Δθ| > 10° trên cả nx200 và nx400 (dg0 |θ| < 3°).
- "Hiệu ứng tải lớp (b) lặp lại": M2 e < 0 và |e − e_bài| ≤ 1,5 điểm % ở cả hai lưới (e_bài = −3,92 / −2,48 %).
- Một lưới đạt, một không → "lặp lại một phần (phụ thuộc lưới)". Ca không xong không vào phán quyết.
