# Vòng 12-L — lưới nhiễu trên khe hình học: đường nứt và độ hụt tải còn không? (ghi trước, 10/12/2026)

Mở bởi 12-K (điểm N1, `ket-qua/2026-12-10-vong12-K/DIEM-YEU-MOI.md`). Trên lưới cấu trúc đối xứng qua mặt khe,
"nứt thẳng" của mọi sơ đồ không phụ thuộc thứ tự là hệ quả đối xứng, nên kiểm đường nứt ở đó không mang thông tin.
Câu hỏi trên khe hình học với lưới NHIỄU (không đối xứng):
- (a) DG0, cực đại nút (cg1nmax), trung bình nút (cg1nmean) còn nứt thẳng (|θ − θ_DG0| < 3°)?
- (b) độ hụt tải e của cg1nmax / cg1nmean còn (dấu, độ lớn so với −16,88 % / −7,03 % của lưới đều)?
- (c) tán xạ e và θ qua hạt giống (bất định số) bao nhiêu?

## Mã
Nhánh `vong12-L-jitter-geom` (d856537): `_geom_build` thôi chặn `--jitter`; `--notch geom --jitter > 0` đòi
`--sharpnotch`. Nhiễu dùng nguyên `_jitter_mesh` cũ (dịch tối đa 0,2h theo x và y, hàm băm splitmix64 theo
chỉ số lưới (i, j) và hạt giống). Cố định: nút biên; nút y = 0,5, x ≤ 0,5 (|y_g − 0,5| < 0,4h và x_g < 0,5 + 0,4h)
— gồm nút khe phía dưới, bản sao phía trên (cùng (i, j) → cùng khoá băm, cùng toạ độ x; cả hai không dịch) và
nút mũi khía (0,5; 0,5). Nút trên mặt nứt dự kiến y = 0,5, x > 0,5 BỊ dịch (mục đích). Số nút dịch kỳ vọng
nx200: (nx − 1)² − nx/2 = 39 501. Đường cũ (không `--jitter`) không đổi lệnh nào.
Hồi quy: `.github/workflows/hoi-quy-12L.yml` — mã cũ (a22b767) vs mới, jitter 0, 40 bước, nx200 khe hình học,
dg0 và cg1nmax, so từng byte loaddisp và H-INVARIANT; thử khói `--jitter 0.2 --seed 1` dg0 5 bước 1 và 2 nhân
(số nút dịch, EXIT). Chỉ gộp vào main và chạy ca khi hai phép so TRÙNG TỪNG BYTE và khói EXIT=0 với 39 501 nút dịch.

## Ca (ghi trước, 10 ca, nx200, 1 nhân)
`.github/chay-noi-vong12-L.json`, workflow `chay-noi-11D.yml` (log vào `ket-qua/2026-11-24-vong11-D`).
Args như KB_*_geo_n1 (`chay-noi-vong11-A-geo200.json`) + `--jitter 0.2 --seed S`:
KL_{dg0,cg1nmax,cg1nmean}_j02s{1,2,3}_geo_n1 (9 ca) + KL_cg1_j02s1_geo_n1 (cg1 ghi đè, hạt giống 1).

## Đo (không đổi sau khi thấy số)
- F_max (và F_init δ 0,10 báo kèm): `code/tai_khoi_nut.py`; θ = "goc TB" hàng Λ = 6ℓ của
  `code/measure_kink.py --ell 0.01 --dmin 0.2 --x0 0.60 --ve` (do workflow chạy, `goc_<tag>.txt`).
- e = (F_max − F_DG0)/F_DG0 với DG0 CÙNG hạt giống. Δθ = θ − θ_DG0 cùng hạt giống.
- Tham chiếu lưới đều (11-A, nx200): DG0 768,10, θ −0,03°; cg1nmax e −16,88 %, θ 0,00°; cg1nmean e −7,03 %,
  θ 0,00°; cg1 e −3,73 %, θ −37,81°.

## Phán quyết (định trước)
(a) Mỗi sơ đồ cg1nmax, cg1nmean: |Δθ| < 3° ở cả 3 hạt giống → "nứt thẳng như DG0"; |Δθ| > 10° ở ít nhất một
hạt giống → "lệch khỏi DG0"; còn lại → "lẫn". DG0: |θ_DG0| < 3° cả 3 hạt giống → "DG0 thẳng trên lưới nhiễu";
> 10° ở một hạt giống → "DG0 lệch"; còn lại "lẫn". cg1 (1 hạt giống): báo θ, Δθ — chỉ báo kèm (phân biệt được
sơ đồ phụ thuộc thứ tự nếu |Δθ| > 10°).
(b) Mỗi sơ đồ: ē = trung bình e qua 3 hạt giống, so với e lưới đều e₀:
cả 3 e cùng dấu với e₀ và |ē − e₀| < 2 điểm % → "độ hụt giữ nguyên"; |ē − e₀| > 5 điểm % hoặc có hạt giống đổi
dấu → "độ hụt thay đổi"; còn lại → "lẫn". cg1 báo kèm.
(c) Tán xạ qua hạt giống: R_e = max − min của e (điểm %) và R_θ = max − min của θ (độ), mỗi sơ đồ; R_F0 =
(max − min)/trung bình F_DG0. Tất cả R_e < 2 điểm %, R_θ < 3°, R_F0 < 2 % → "bất định số nhỏ (không che kết
luận a, b)"; có R_e > 5 điểm % hoặc R_θ > 10° hoặc R_F0 > 5 % → "bất định số lớn"; còn lại → "lẫn".
Ca không xong (chưa qua đỉnh / lỗi): báo, loại khỏi phán quyết; nếu mất cả hạt giống của DG0 thì sơ đồ cùng
hạt giống cũng loại. Không viết vào bản thảo.

## Bổ sung trước khi chạy ca (10/12, 18:20 UTC)
Hồi quy lần 1 (run 48603244949, cũ a22b767 vs d856537): ĐẠT (dg0, cg1nmax trùng từng byte; khói 1/2 nhân EXIT=0,
39 501 nút dịch; bản sao/nút khe/mũi khía cố định, 99/99 nút y = 0,5, x > 0,5 bên trong dịch). Trong lúc đó main
thêm `--refine-tip`/`--stagtol` (ad92f33) → cùng sửa đổi đặt lại trên main mới (nhánh `vong12-L-jitter-geom2`,
a249f49); hồi quy lần 2 cùng quy trình, kết quả `hoi-quy2/`. Gộp và chạy ca chỉ khi lần 2 đạt.
Hồi quy lần 2 (run 48613768404, cũ ad92f33 vs a249f49): ĐẠT (cùng các tiêu chí). Main lại thêm nhánh của 12-B/D/J/M/O
(11ac7c2) — đoạn sửa 12-L (7 dòng, chỉ điều kiện chặn trong `_geom_build`) áp nguyên văn lên 11ac7c2, diff khớp
từng dòng với bản đã hồi quy; gộp vào main 10/12 19:10 UTC và chạy ca.
