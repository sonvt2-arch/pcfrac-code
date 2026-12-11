# Vòng 12-L — kết quả (đo theo GHI-TRUOC.md)

Mã: `--notch geom --jitter` (gộp main 10/12, hồi quy run 48603244949 và 48613768404 trùng từng byte, khói 1/2 nhân
EXIT=0, 39 501 nút dịch; bản sao nút khe, nút khe, mũi khía cố định; 99/99 nút y = 0,5, x > 0,5 bên trong dịch).
Ca: run chay-noi-11D 48624089623, cả 10 ca xong ở chặng 1 (EXIT=0, qua đỉnh; chặng 2 rỗng đã hủy). Log/loaddisp/goc ở
`ket-qua/2026-11-24-vong11-D/*KL_*_j02s*_geo_n1*`. Đo: `code/tai_khoi_nut.py` (F_init δ 0,10 = F_max ở mọi ca);
θ = "goc TB" hàng Λ = 6ℓ của `measure_kink.py --ell 0.01 --dmin 0.2 --x0 0.60 --ve`.

| sơ đồ | hạt giống | F_max (N/mm) | e so DG0 cùng hạt giống | θ 6ℓ | Δθ = θ − θ_DG0 |
|---|---|---|---|---|---|
| dg0 | 1 / 2 / 3 | 771,89 / 764,37 / 766,98 | — | −0,81° / 0,15° / −0,15° | — |
| cg1nmax | 1 / 2 / 3 | 602,95 / 624,36 / 622,06 | −21,89 / −18,32 / −18,89 % | 0,33° / −0,01° / −0,13° | 1,14° / −0,16° / 0,02° |
| cg1nmean | 1 / 2 / 3 | 709,94 / 719,45 / 715,01 | −8,03 / −5,88 / −6,78 % | −1,26° / 0,21° / −0,02° | −0,45° / 0,06° / 0,13° |
| cg1 (ghi đè) | 1 | 736,17 | −4,63 % | −38,02° | −37,21° |

Lưới đều (11-A, nx200): DG0 768,10, θ −0,03°; e₀ cg1nmax −16,88 %, cg1nmean −7,03 %, cg1 −3,73 % (θ −37,81°).

## Phán quyết (định trước)
- (a) DG0: |θ| ≤ 0,81° < 3° cả 3 hạt giống → **DG0 thẳng trên lưới nhiễu**. cg1nmax: |Δθ| ≤ 1,14° → **nứt thẳng như DG0**.
  cg1nmean: |Δθ| ≤ 0,45° → **nứt thẳng như DG0**. Báo kèm: cg1 ghi đè vẫn rẽ −38° (Δθ −37,2°) trên lưới nhiễu —
  phép kiểm đường nứt trên lưới nhiễu vẫn tách được sơ đồ phụ thuộc thứ tự khỏi sơ đồ không phụ thuộc thứ tự.
- (b) cg1nmax: ē = −19,70 %, cả 3 âm, |ē − e₀| = 2,82 điểm % → **lẫn** (độ hụt còn, cùng dấu, lớn hơn lưới đều ~3 điểm).
  cg1nmean: ē = −6,89 %, cả 3 âm, |ē − e₀| = 0,14 điểm % → **độ hụt giữ nguyên**. cg1 (báo kèm): −4,63 % (lưới đều −3,73 %).
- (c) R_e: cg1nmax 3,57, cg1nmean 2,15 điểm %; R_θ: DG0 0,96°, cg1nmax 0,46°, cg1nmean 1,47°; R_F0 = 0,98 % →
  không đạt "nhỏ" (R_e > 2), không chạm "lớn" → **lẫn** (bất định số do lưới ~2–4 điểm % trên e, < 1,5° trên θ;
  không che kết luận a và dấu/độ lớn bậc của b).

## Một câu đề xuất cho bài
Trên lưới nhiễu ±0,2h phá đối xứng qua mặt khe, DG0, cực đại nút và trung bình nút vẫn nứt thẳng (|Δθ| ≤ 1,2° qua 3 hạt
giống) trong khi nội suy ghi đè vẫn rẽ ~38°, và độ hụt tải của cực đại nút / trung bình nút giữ dấu và bậc
(−19,7 ± 1,8 % / −6,9 ± 1,1 % so với −16,9 % / −7,0 % trên lưới đều), nên kết luận về đường nứt và độ hụt tải không phải
hệ quả của đối xứng lưới.
