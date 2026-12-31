# Vòng 14-B — số hạng D và surfing theo lưới (ghi trước, 22/12/2026)

Câu hỏi: đẳng thức P = d(E_el + E_s)/dt − D có khép trên tính toán không, D (và hai phần D_luu, D_tach) mang
dấu gì, giảm theo h/ℓ ra sao, và D tích luỹ trước đỉnh có xếp hạng độ hụt tải của bảy cách lưu H không.

## Mã (chỉ thêm)
- `code/do_D.py` + cờ `--do-D` của `code/benchmark_A.py`: mỗi bước in dòng `DOD` (định nghĩa ở đầu `do_D.py`):
  E_el = ∫g(d)ψ0 (ψ0 toàn phần, dạng lai), E_s = Gc Γ(d), công ngoài dW (hình thang, từ phản lực),
  D_luu = ∫2(1−d)(H − ψ0+)Δd, D_tach = −∫2(1−d)ψ0−Δd (ψ0+, ψ0 lấy từ u của phần tử, Gauss bậc 8;
  d, H, u cuối bước), phần dư r = ΔE_el + ΔE_s − dW − (D_luu + D_tach) và các tổng cộng dồn.
- Đẳng thức rời rạc chính xác dùng làm kiểm sổ sách (rc):
  ΔE_el + ΔE_s − (dW + ρ) = D_H − D_ψ* − R + κ, ψ* = σ0(u_n):ε(u_{n+1})/2,
  R = ∫ψ*Δd² + Q_s(Δd) (sai số bước tải), ρ lệch cân bằng, κ = ⟨F_d, Δd⟩ lệch dừng của bài hư hỏng.
- `--refine-box X0,X1,HY`: lưới Q1 tích tenxơ, mịn dọc CẢ đường nứt (`--refine-tip` chỉ mịn quanh mũi khe).
- Hồi quy `.github/workflows/hoi-quy-surfing.yml` (mã main cũ vs nhánh): không cờ → loaddisp và H-INVARIANT
  trùng từng byte (dg0, cg1nmax, quad SENT; dg0 surfing); có cờ → loaddisp vẫn trùng; 1 nhân = 4 nhân;
  |rc| / max|cW| < 1e-8. Không đạt thì không chạy ca chính.

## Ca
AT2, ℓ = 0,01, amor, E = 210000, ν = 0,3, Gc = 2,7, khe hình học.
- Surfing (80 bước, K²/E' = Gc(1 + h/2ℓ), da = ℓ/4): dg0, cg1nmax, cg1nmean, quad ở h/ℓ = 1/2 (lưới đều
  nx200, đúng lệnh 12-G), 1/4, 1/8 (hộp min 0,46 ≤ x ≤ 0,72, |y − 0,5| ≤ 0,04, nền h/ℓ = 1/2);
  dg0 và cg1nmax thêm 1/16. h trong Gc_eff là h mịn.
- SENT (--steps 800 --umax 0,008, như 11-A): dg0, quad, cg1, cg1nmax, cg1nmean, cg1l2, cg1avg ở nx200, nx400.
  cg1 chạy 1 nhân (ghi đè phụ thuộc phân hoạch), còn lại 4 nhân.

## Đo và phán quyết (không đổi sau khi thấy số)
1. **Khép.** Tại cuối ca (surfing) và tại đỉnh tải (SENT): |Σr| / W (W = Σ dW) ≤ 1 % → KHÉP; > 5 % → KHÔNG KHÉP;
   còn lại → KHÉP MỘT PHẦN. Báo tách Σr = −ΣR + Σ(D_ψ(n+1) − D_ψ*) + Σρ + Σκ. Surfing: thêm cửa sổ dừng bước
   61–80: |Σr| so với ΔE_s của cửa sổ.
2. **Dấu.** D_tach ≤ 0 theo cấu trúc. Dự đoán: cg1nmax D_luu > 0 và D > 0 ở mọi lưới, |D_tach| ≤ 0,1 D_luu.
   dg0, quad, cg1nmean: D > 0 nhưng nhỏ hơn cg1nmax. cg1, cg1l2, cg1avg: không đoán dấu (H có thể < ψ0+).
3. **Cân bằng lan dừng (surfing).** Trong cửa sổ 61–80, mỗi đại lượng chia Δx_t·Gc_eff:
   e_s = ΔE_s, δ = ΣD. Dự đoán J/Gc_eff = e_s − δ trong 5 % ở mọi sơ đồ × lưới. Suy từ số 12-G
   (dGs/dx − J), dự đoán δ: cg1nmax 0,5–0,75; cg1nmean 0,2–0,35; dg0 và quad ≤ 0,12 (ở h/ℓ = 1/2, 1/4).
4. **Bậc theo h.** p = log2(|δ(h)| / |δ(h/2)|) giữa hai lưới mịn nhất của sơ đồ. p < 0,3 → KHÔNG GIẢM;
   p ≥ 0,7 → GIẢM (bậc ≥ 1); còn lại → GIẢM CHẬM. Dự đoán: cg1nmax KHÔNG GIẢM (như e của J: −26 → −24 %);
   dg0 GIẢM. quad, cg1nmean: không đoán.
   Báo kèm J/Gc_eff − 1 từng lưới (ngưỡng 12-G: < 2 % ĐÚNG, > 5 % SAI).
5. **Xếp hạng SENT.** u* = tải nhỏ nhất trong bảy đỉnh của cùng lưới. Tương quan hạng Spearman giữa ΣD(u*)
   và độ hụt 1 − F_max/F_max(dg0): ≥ 0,75 ở cả hai lưới → D XẾP HẠNG ĐƯỢC; ≤ 0,4 → KHÔNG; còn lại → MỘT PHẦN.
   Báo kèm ρ cho ΣD_luu và cho ΣD tại đỉnh của từng sơ đồ.
6. Ca không chạy xong: báo, không phán quyết.

## Bổ sung trước khi có số (22/12, sau kết quả việc A; thay các chỗ tương ứng ở trên)
Nguồn: `doc/LY-THUYET-4-CAN-BANG-NANG-LUONG.md` (Pervious-Concrete, 6d7f7c6). Chưa có số nào của việc B; run
hồi quy 51028878388 (mã cũ) đã huỷ trước khi ghi kết quả.

**Mã.** Cộng theo bước tải (D đầu–cuối bước) lệch cỡ bằng chính D khi nứt lan. `do_D.py` nay cộng TRONG TỪNG VÒNG
so le, dùng hiệu g: D = Σ∫(g(d^j) − g(d^{j+1}))(H^{j+1} − ψ0(u^{j+1})) (D_luu với ψ0+, D_tach phần ψ0−),
A_u = Σ∫g(d^j)ψ0(u^{j+1} − u^j), A_d = Σ[J_H(d^j) − J_H(d^{j+1})], W1 = F¹·Δū; Gauss 4×4.
Đẳng thức: Δ(E_el + E_s) = W1 − A_u − A_d + D. Phần dư r = ρ (sai số CG) + làm tròn; rc = r − ρ. Sai số SNES
không vào phần dư, chỉ có thể làm A_d âm (in minAd). Cách cũ giữ làm cột phụ (Dbuoc, Wt).

**Phán quyết 1 (khép), thay:** max|rc|/W < 1e-8 và |Σρ|/W ≤ 1 % → KHÉP; |Σρ|/W > 5 % → KHÔNG KHÉP; còn lại
MỘT PHẦN. Hồi quy đòi rc < 1e-8.

**Phán quyết 3 (lan dừng), thay:** G = Δ(W1 − E_el)/(Δx_t·Gc_eff) trong cửa sổ 61–80; theo đẳng thức
G = e_s − δ + α (α = Σ(A_u + A_d)/(Δx_t Gc_eff)). Dự đoán |J/G − 1| ≤ 6 %. Chia cho độ tiến của ĐỈNH nứt.
Ca không đạt điều kiện dừng của 12-G (trôi J ≤ 2 %), nhất là dg0, thì chạy thêm bước (x_c đi xa hơn).

**Dự đoán số** (mục 6 tệp lý thuyết, mã nhỏ độc lập, x_c đi 8ℓ; đơn vị Gc, chưa chia Gc_eff):

| Cách lưu | D' ở h/ℓ = 1/2; 1/4; 1/8 | J/Gc_eff ở 1/2; 1/4; 1/8 |
|---|---|---|
| cg1nmax | 0,831; 0,539; 0,361 | 0,748; 0,769; 0,822 |
| cg1nmean | 0,385; 0,233; 0,148 | 1,019; 1,004; 1,009 |
| quad | 0,051; 0,059; 0,062 | 1,019; 1,017; 1,021 |
| dg0 | 0,082; 0,074; 0,068 | 0,988; 0,996; 1,010 |

(D' − A') ở 1/8: cg1nmax 0,345, cg1nmean 0,129. Ngoại suy của việc B cho 1/16 (chưa ai tính): cg1nmax
D' ≈ 0,23 (0,19–0,27), J/Gc_eff ≈ 0,87 (0,84–0,91); dg0 D' ≈ 0,065, J/Gc_eff 0,98–1,02.
Vì vậy phán quyết 4: cg1nmax nay dự đoán GIẢM CHẬM (p ≈ 0,6), trái dự đoán "KHÔNG GIẢM" ghi ở trên; giữ cả
hai để đối chiếu. D_luu ≥ 0 từng vòng cho cg1nmax và quad (quad: có thể âm cỡ 1e-8 do tính bằng 4×4);
dg0, cg1avg có thể có vòng D_luu < 0.
**SENT:** dự đoán D − A tại đỉnh (A = A_u + A_d) lớn nhất ở cg1nmax, dg0 ≤ 0, Spearman với độ hụt ≥ 0,89.
Báo Spearman cho cả ΣD (tiêu chí 5, ngưỡng giữ nguyên) và Σ(D − A).

## Bổ sung vận hành (22/12, 13:35 UTC; trước khi phân tích ca nào)
Run 51051505689: bốn ca surfing h/ℓ = 1/8 dừng ở bước 24–29, vết nứt chưa lan, vì bài hư hỏng quá 20 lần hết
trần 40 vòng SNES (−5), đúng như nx800 của 11-A. Chạy lại MỌI ca surfing với `--maxbad 100000` (chỉ nâng ngưỡng
dừng; bộ giải, ca, đo, phán quyết giữ nguyên). Đẳng thức đúng cả khi bài hư hỏng chưa hội tụ; báo kèm số bước
SNES=−5 và minAd. Huỷ 51051486747 và 51051505689; SENT giữ nguyên.

## Bổ sung vận hành (22/12, 23:40 UTC; sau khi thấy số h/ℓ = 1/2 và 1/4)
cg1nmax h/ℓ = 1/4: đỉnh nứt tới x = 0,775 ở bước 80, ra khỏi hộp mịn (x ≤ 0,72); trôi J 16,6 %, không đạt điều
kiện dừng. Lỗi đặt hộp, không phải kết quả. Chạy lại cg1nmax ở 1/4, 1/8, 1/16 với hộp 0,46 ≤ x ≤ 0,80 (tag
S14b_, `.github/vong14-B-surf-c.json`); mọi thứ khác giữ nguyên. Số của ba ca hộp ngắn không dùng để phán quyết.
Các sơ đồ khác có đỉnh ≤ 0,66, không ảnh hưởng.
