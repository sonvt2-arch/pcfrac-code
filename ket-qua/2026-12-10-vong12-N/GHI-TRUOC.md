# Vòng 12-N — GHI TRƯỚC (10/12/2026, trước mọi lần chạy)

Mở bởi 12-K, điểm N4 (DIEM-YEU-MOI.md). Kiểm **cấp toán tử**, không giải phase-field.

## Câu hỏi
Với trường chuyển vị giải tích ĐÓNG BĂNG nội suy lên Q1 (u_h = I_h u), mỗi sơ đồ lưu H
(H = max(0, ψ0+ lưu), H khởi đầu 0, một lần cập nhật) sai bao nhiêu so ψ0+(u) chính xác, bậc hội tụ
bao nhiêu, và trên trường đầu khe (trường hợp của bài) thứ tự sai số ∫H có trùng thứ tự F_max nx200 không?

## Ca
- Lưới: Q1 cấu trúc trên [0,1]², một nhân (serial). T1: `create_unit_square` quad, nx = 25, 50, 100, 200, 400, 800.
  T2: lưới khe hình học **chép nguyên `_geom_build`** của benchmark_A.py (nút nhân đôi y = 0,5 + 1e-8, x < 0,5),
  nx = 50, 100, 200, 400, 800 (nx = 25 lẻ, `--notch geom` cần nx chẵn; hộp 4ℓ thẳng hàng với cạnh ô khi nx chia hết 50).
- Vật liệu: E = 210000, ν = 0,3, biến dạng phẳng, Amor (K = λ+µ, như `psi_pos` benchmark_A.py).
- T1 (trơn): u_x = 1e-3 (x + 0,2 sin πx cos πy), u_y = 1e-3 (0,5 y + 0,1 cos πx sin πy); tr ε ≥ 1e-3(1,5 − 0,3π) > 0
  khắp nơi ⇒ ψ0+ trơn (không có nếp ⟨tr⟩+).
- T2 (Williams mode I, chỉ số hạng kỳ dị, K_I = 1, đầu khe (0,5; 0,5), khe dọc y = 0,5, x < 0,5): u theo công thức
  biến dạng phẳng κ = 3 − 4ν; ε chính xác từ σ Williams. Nút trên mặt khe: bản gốc (y = 0,5) θ = −π, bản sao θ = +π.
  ψ0+ = g(θ)/r (kỳ dị 1/r, ψ ∈ L¹ nhưng ∉ L²).
- 8 sơ đồ, **chép nguyên lệnh** của benchmark_A.py (không sửa benchmark_A.py; script mới `code/vong12N.py`):
  dg0, quad (Gauss 2×2), cg1 (ghi đè, `psi_fn.interpolate` trên V_d), cg1nmax, cg1nmean, cg1l2 (chiếu L2, cùng
  LinearProblem/CG+Jacobi rtol 1e-12), cg1avg, dg1nut. Chạy bằng workflow `.github/workflows/vong12-N.yml`
  (container dolfinx/dolfinx:stable, một job).

## Đại lượng (ψ chính xác tại điểm; H_h như phương trình hư hỏng thấy nó)
H_h: dg0 hằng/ô; cg1* nội suy Q1; dg1nut DQ1; quad chỉ có tại 2×2 điểm của nó.
1. e_∫ = (∫_R H_h − ∫_R ψ)/∫_R ψ, hộp R = [0,5; 0,54] × [0,46; 0,54] (4ℓ, ℓ = 0,01, như 11-J). ∫_R H_h bằng Gauss 2×2
   (chính xác cho Q1, là quy tắc của quad). ∫_R ψ: T2 giải tích ∫ g(θ)R(θ)dθ (Gauss–Legendre 3 đoạn); T1 Gauss 20×20/ô-hộp.
2. Sai số chuẩn tương đối: L1 = ‖H_h−ψ‖₁/‖ψ‖₁ (Ω); L2 tương tự; L∞ = max|H_h−ψ| / max ψ (trên các điểm đánh giá).
   Điểm đánh giá: Gauss 4×4/ô; các ô chứa đầu khe (T2) chia lũy tiến 12 mức về đỉnh đầu khe, Gauss 4×4 mỗi ô con.
   quad: chỉ tại 2×2 điểm của nó với trọng số 2×2 (không có giá trị giữa điểm).
   T2: L2, L∞ trên Ω KHÔNG xác định (ψ ∉ L², không bị chặn) → chỉ báo L1; L2 và L∞ báo trên Ω \ đĩa r < 0,1 (phụ).
3. e_* = (H_h(x*) − ψ(x*))/ψ(x*) tại điểm Gauss 2×2 gần đầu khe nhất, ô [0,5; 0,5+h]² (T2; T1 cùng điểm cho tham khảo).
4. Bậc quan sát p = độ dốc bình phương tối thiểu của log|e| theo log h trên ba lưới mịn nhất (200/400/800).
5. R1*: cg1nmax ≥ chính xác? — dấu e_∫ và e_* của cg1nmax trên T2.

## Phán quyết định trước
- **T1, mỗi sơ đồ** theo p của L2: "bậc 2" nếu p ≥ 1,8; "bậc 1" nếu 0,8 ≤ p < 1,8; "dưới bậc 1" nếu p < 0,8.
  (Cùng thang cho p của e_∫, báo kèm.)
- **T2, thứ tự (chính)**: ρ_s = Spearman(e_∫ có dấu tại nx200, −F_max nx200) trên 8 sơ đồ; F_max nx200 (N/mm, đã có):
  dg0 768,10; cg1 739,42; cg1l2 738,03; cg1avg 782,44; cg1nmax 638,44; cg1nmean 714,08 (phan-tich-H);
  quad 743,26 (11-D, max loaddisp_KD_quad_geo_n1); dg1nut 706,83 (11-F).
  **Khớp** nếu ρ_s ≥ 0,8; **không khớp** nếu ρ_s < 0,5; còn lại **lẫn**. Phụ: cùng phép thử với |e_∫| (gợi ý gốc).
- **T2, độ lớn**: |e_∫| tại nx800 < 2 % "đúng", > 5 % "lệch", còn lại "lẫn" (mỗi sơ đồ).
- **T2, bậc của e_∫**: thang như T1. Dự đoán (không phải phán quyết): tự đồng dạng ⇒ e_* không đổi theo h (p ≈ 0),
  e_∫ ~ O(h) (p ≈ 1).
- **R1***: giữ nếu e_∫(cg1nmax) > 0 và e_*(cg1nmax) > 0 ở mọi nx trên T2.

## Tự kiểm (trong script, trước khi đo)
ε chính xác so sai phân trung tâm của u chính xác tại 5 điểm: sai lệch tương đối < 1e-5, nếu không → dừng.
Không đổi ngưỡng/đại lượng sau khi thấy số.
