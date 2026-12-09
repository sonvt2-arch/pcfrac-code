# Vòng 11-I — kết quả (đo theo GHI-TRUOC.md, 09/12/2026)

Run 48131992657 (chay-noi-11D.yml): cả ba ca KI_WU_*_geo_nx400_n1 "fracture peak confirmed", EXIT=0
(cg1nmean 1 chặng, cg1nmax 2, dg0 4). Log/kết quả: `ket-qua/2026-11-24-vong11-D/{A_,B_,goc_,loaddisp_}KI_WU_*`.
F tính bằng N/mm; F_init (δ 0,10) = F_max ở cả ba ca (`code/tai_khoi_nut.py`), nên e_init = e_max.

## F
| ca | F_max nx400 | u đỉnh | e so DG0 nx400 | phán quyết nx400 | F_max nx200 (11-E) | phán quyết nx200 | ΔF nx200→nx400 |
|---|---|---|---|---|---|---|---|
| dg0 | 1,8478 | 2,16e-3 | — | — | 1,8595 | — | −0,63 % |
| cg1nmax | 1,8328 | 2,07e-3 | −0,81 % | khớp | 1,8332 | khớp (−1,41 %) | −0,02 % |
| cg1nmean | 1,8441 | 1,95e-3 | −0,20 % | khớp | 1,8519 | khớp (−0,41 %) | −0,42 % |

→ Kết luận F của 11-E **bền lưới**: cả hai sơ đồ nút vẫn "khớp" DG0, |e| còn nhỏ hơn ở nx400; F_max mọi ca đổi < 1 % khi mịn, quanh ước giải tích 1,83 N/mm (KIEM-THANG-WU.md).

## θ 6ℓ (`measure_kink.py --ell 0.01 --dmin 0.2 --x0 0.60 --ve`, dòng Λ = 0,06)
| ca | θ nx200 (sai số) | θ nx400 (sai số) | đọc |
|---|---|---|---|
| dg0 | +32,91° (1,54°) | +24,95° (6,19°) | nghiêng, cùng dấu; nx400 đo lệch lớn (δ 0,32ℓ), bản đồ có nhánh mờ đi xuống |
| cg1nmax | +1,89° (2,59°) | **−34,27°** (1,91°) | thẳng → nghiêng 34°: **không bền lưới** |
| cg1nmean | −33,44° (1,73°) | −33,12° (1,28°) | nghiêng, ổn định |

→ θ **không bền lưới** và không gắn với sơ đồ H: ở nx400 cả ba ca đều nghiêng |θ| ≈ 25–34° (> 10°), dấu tuỳ ca
(dg0 lên, cg1nmax/cg1nmean xuống); ca "thẳng" duy nhất của 11-E (cg1nmax nx200) biến mất khi mịn.
Phù hợp cảnh báo 1 của KIEM-THANG-WU.md: với bộ tham số lai (l_ch ≈ 46 m ≫ mẫu), nứt chọn một trong hai nhánh
đối xứng ±~30° theo nhiễu số. Vì vậy **không nên** dùng θ của WU để phân biệt sơ đồ H; chỉ F là kết luận dùng được.

Không viết vào bài.
