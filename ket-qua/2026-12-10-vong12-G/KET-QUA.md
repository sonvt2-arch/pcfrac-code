# Vòng 12-G — nghiệm chuẩn surfing: G so với Gc hiệu dụng (kết quả, 15/12/2026)

Ghi trước: `GHI-TRUOC.md`. Mã: `code/benchmark_A.py --load surfing` (gộp main sau 4 lần hồi quy trùng từng byte
dg0/cg1nmax/quad, khói 1 nhân = 2 nhân, J bước 1 khớp K²/E' trong 0,37 %). Ca: AT2, ℓ = 0,01, amor, khe hình học,
80 bước, K²/E' = Gc(1 + h/(2ℓ)), trường K dịch ℓ/4 mỗi bước. Chạy: run 48633615372 (cg1nmax/cg1nmean nx200) và
48837319416 (`chay-noi-12G.yml`, ghim DOLFINx v0.11.0 sau khi `stable` đổi sang v0.12.0). Log:
`ket-qua/2026-11-24-vong11-D/A_KS12_*.log`; bảng tính bằng `phan_tich.py` (cửa sổ bước 61–80), bản lưu `bang.md`.
Gc_eff = Gc(1 + h/(2ℓ)): nx200 1,25 Gc; nx400 1,125 Gc.

| Sơ đồ | Lưới | Ĵ/Gc | Ĵ/Gc_eff | e | Trôi J | Δx_t (60→80) | J₂/J | x_c − x_t | Phán quyết lưới |
|---|---|---|---|---|---|---|---|---|---|
| DG0 | 200 | 1,2147 | 0,9717 | −2,83 % | 0,25 % | 0,050 | 0,975 | +0,014 | lẫn |
| DG0 | 400 | 1,1178 | 0,9936 | −0,64 % | 0,21 % | 0,050 | 0,982 | +0,018 | đúng |
| cg1nmax | 200 | 0,9219 | 0,7375 | −26,25 % | 0,22 % | 0,050 | 0,982 | −0,065 | sai |
| cg1nmax | 400 | 0,8592 | 0,7638 | −23,62 % | 0,32 % | 0,048 | 0,986 | −0,059 | sai |
| cg1nmean | 200 | 1,2765 | 1,0212 | +2,12 % | 0,01 % | 0,050 | 0,980 | +0,029 | lẫn |
| cg1nmean | 400 | 1,1320 | 1,0062 | +0,62 % | 0,01 % | 0,050 | 0,984 | +0,020 | đúng |
| quad | 200 | 1,2662 | 1,0129 | +1,29 % | 0,07 % | 0,055 | 0,976 | +0,027 | đúng |
| quad | 400 | 1,1439 | 1,0168 | +1,68 % | 0,12 % | 0,050 | 0,982 | +0,025 | đúng |

Mọi ca đạt điều kiện hợp lệ (trôi J ≤ 2 %, mũi nứt lan ≥ 0,03 mm trong cửa sổ). Độc lập đường: hai vành lệch
1,4–2,5 %. Báo kèm: tốc độ năng lượng mặt dGs/dx_t / Gc_eff = 1,04–1,09 (DG0, quad), 1,24–1,38 (cg1nmean),
1,28–1,47 (cg1nmax) — Γ(d) toàn miền đếm cả lớp hư hỏng khuếch tán, không vào phán quyết.

## Phán quyết (theo ngưỡng ghi trước)
- **quad: ĐÚNG** — G = Gc_eff trong 1,3–1,7 % ở cả hai lưới.
- **cg1nmax: SAI** — G = 0,74–0,76 Gc_eff ở cả hai lưới: cực đại nút thổi phồng lực đẩy, vết nứt lan khi mới nhận
  ~3/4 năng lượng cần thiết; mũi nứt chạy trước tâm trường K 0,06 mm. Đây là cơ chế của F_max SENT thấp hơn DG0
  (−16,88 / −13,76 %), và sai số không giảm theo lưới (−26,3 → −23,6 %).
- **DG0: lẫn (phụ thuộc lưới)** — −2,83 % (nx200) → −0,64 % (nx400), hội tụ về Gc_eff.
- **cg1nmean: lẫn (phụ thuộc lưới)** — +2,12 % → +0,62 %, hội tụ về Gc_eff.
- Ĵ/Gc thô giảm theo lưới đúng như 1 + h/(2ℓ) dự đoán (DG0 1,215 → 1,118 so với 1,25 → 1,125): độ dai rời rạc
  của AT2 theo đúng hệ số Bourdin ở các sơ đồ đúng.

## Đề xuất cho bài
Nghiệm chuẩn surfing cho thấy DG0, trung bình nút và điểm cầu phương tái lập năng lượng giải phóng G = Gc(1 + h/(2ℓ))
trong 2 % khi lưới mịn, còn cực đại nút cho G chỉ bằng 0,74–0,76 Gc_eff ở mọi lưới — nên cực đại nút là sơ đồ sai
về năng lượng, và tải đỉnh thấp của nó là hệ quả trực tiếp của sai số này.
