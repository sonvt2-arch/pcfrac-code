# Vòng 12-E — kết quả (đo theo GHI-TRUOC.md, 15/12/2026)

WU, tham số nhất quán E 33 000 MPa, ν 0,2, ft 2,9 MPa (cờ `--ft` mới), Gc 2,55·10⁻⁴ N/mm → l_ch = 1,00 mm, ℓ = 0,01 mm; khe hình học kéo, 4 nhân, dolfinx v0.11.0.
Run 48884246775 (chay-noi-11D.yml, ds `.github/chay-noi-vong12-E.json`): 8/8 ca "fracture peak confirmed", EXIT=0 (nx400 1 chặng, nx600 2 chặng). Log: `ket-qua/2026-11-24-vong11-D/{A_,B_,loaddisp_,truong/}LE_WUc_*`.
(Run 48697809368 trước đó hỏng cả 8 ca ngay lúc khởi động do ảnh dolfinx:stable lên 0.12 — đã huỷ, xoá log, không dùng.)
Mã: `--ft` gộp main sau 2 lần hồi quy trùng từng byte (`hoi-quy-1/` 6/6 ca, `hoi-quy-2/` 4/4 ca + khói).

## F (khoi_nut của code/tai_khoi_nut.py; F_init δ0,10 = F_max ở mọi ca)
| hspace | F_max nx400 (h/ℓ 0,25) | e so DG0 | đọc | F_max nx600 (h/ℓ 0,167) | e so DG0 | đọc |
|---|---|---|---|---|---|---|
| dg0 | 1,3540 | — | — | 1,3480 | — | — |
| cg1nmax | 1,3875 | **+2,47 %** | lẫn | 1,3685 | **+1,52 %** | khớp |
| cg1nmean | 1,3576 | +0,27 % | khớp | 1,3477 | −0,02 % | khớp |
| cg1 | 1,4239 | **+5,16 %** | lệch | 1,4116 | +4,72 % | lẫn |

u đỉnh 8,5–9,5·10⁻⁵ mm (≈ ft·L/E = 8,8·10⁻⁵). Ứng suất danh nghĩa F/b = 0,93 ft (DG0) — gần bền tiết diện thực dù l_ch = 2b. DG0 nx400→nx600: −0,44 %.

## Phán quyết (định trước): **C — "lẫn"**
- Không phải A: cg1nmax không lệch âm ở lưới nào; dấu sai lệch **ngược** AT2 (dương: +2,47 → +1,52 %), co lại khi mịn.
- Không phải B: cg1nmax "lẫn" ở nx400 (khớp ở nx600). cg1nmean khớp cả hai lưới (|e| ≤ 0,27 %).
- cg1 (chiếu L2 ψ⁺ rồi max) lệch dương 5,2 → 4,7 %, giảm chậm theo lưới.

## θ 6ℓ (measure_kink.py --ell 0.01 --dmin 0.2 --x0 0.60 --ve; dòng Λ = 0,06), báo kèm
| hspace | nx400 θ (sai số) | nx600 θ (sai số) |
|---|---|---|
| dg0 | +5,4° (9,8°) | +5,0° (9,3°) |
| cg1nmax | +0,2° (0,8°) | +4,4° (6,8°) |
| cg1nmean | +7,2° (10,6°) | +5,8° (9,9°) |
| cg1 | +45,0° (7,7°) | −20,4° (12,1°) |

dg0/cg1nmax/cg1nmean: nứt thẳng trong sai số đo (|θ| < sai số), ổn định theo lưới — khác hẳn bộ lai 11-I (±25–34°); cg1 nghiêng và đổi dấu theo lưới.

## Kết luận
Với tham số nhất quán (l_ch cùng cỡ dây chằng), sai lệch lưu H tại nút trong mô hình có ngưỡng nhỏ và **dương** (cg1nmax +2,5/+1,5 %, giảm khi mịn; cg1nmean ≈ 0), không phải −10…−17 % như AT2; sai lệch âm lớn của cực đại nút là đặc thù AT2 không ngưỡng.

**Đề xuất cho bài:** Với PF-CZM (Wu) tham số bê tông nhất quán, cực đại nút và trung bình nút cho F_max trong 2,5 % so DG0 và hướng nứt thẳng, nên sai lệch âm lớn của lưu H tại nút là hệ quả của mô hình AT2 không ngưỡng chứ không phải của sơ đồ lưu trữ nói chung.
