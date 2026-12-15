# Vòng 12-O — Phát hiện 2 với chuyển vị Q2 (d Q1): KẾT QUẢ (15/12/2026)

Ghi trước: `GHI-TRUOC.md` (kèm mục bổ sung về ảnh DOLFINx). Mã: `--udeg 2` (gộp main 11ac7c2; hồi quy run
48603590451 trùng từng byte dg0/cg1nmax/quad, khói EXIT=0, số nút V_u = 161 001 đúng, F bước 1 Q2 1,4156 ≤ Q1 1,4178
(−0,16 %), 2 nhân = 1 nhân). Chạy: run 48616137597 (chặng 1, v0.11) + 48881851708 (`chay-noi-12O.yml`, ghim
`dolfinx/dolfinx:v0.11.0`, tiếp từ điểm kiểm). Log/loaddisp/goc: `ket-qua/2026-11-24-vong11-D/*KO_*_u2_n1*`.
Đo: `code/tai_khoi_nut.py` (F_init δ 0,10 = F_max ở cả ba ca); θ 6ℓ: `measure_kink.py --ell 0.01 --dmin 0.2 --x0 0.60 --ve`.

| sơ đồ (nx200, khe hình học, 1 nhân) | F_max Q2 (N/mm) | u_max (mm) | e Q2 (so DG0 Q2) | e Q1 (so DG0 Q1) | θ 6ℓ Q2 |
|---|---|---|---|---|---|
| dg0 | 799,06 | 6,23e-3 | — | — (768,10) | 0,34° |
| quad (Gauss 3×3) | 719,85 | 5,51e-3 | **−9,91 %** | −3,23 % | 0,01° |
| cg1nmax | 565,16 | 4,34e-3 | **−29,27 %** | −16,88 % | 0,00° |

Báo kèm: DG0 Q2 / DG0 Q1 − 1 = +4,03 % (tham chiếu dịch lên theo bậc u, cùng chiều với khoảng cách tới F_∞ = 701,32
lớn thêm). Đường nứt thẳng ở cả ba ca (|θ| ≤ 0,34°).

## Phán quyết (theo ghi trước)
e_cg1nmax = −29,27 % < −5 % → **"Phát hiện 2 còn ở Q2"** — và mạnh hơn Q1 (độ hụt gần gấp đôi: −29,3 % so −16,9 %);
quad cũng hụt rõ hơn (−9,9 % so −3,2 %). Chuyển vị bậc hai làm ψ0+ tại đỉnh phần tử sát đầu khe lớn hơn (biến dạng kỳ
dị được phân giải sắc hơn), nên mọi sơ đồ đánh giá ψ0+ ngoài tâm phần tử lệch DG0 nhiều hơn.

## Đề xuất cho bài
Phát hiện 2 không phải đặc thù phần tử bậc một: với chuyển vị Q2 (d Q1) cực đại nút hụt tải đỉnh 29 % và lưu tại điểm
cầu phương 3×3 hụt 10 % so với DG0 trên cùng lưới, nên khuyến nghị lưu H hằng từng phần tử áp dụng cho cả cấu hình
chuyển vị bậc hai phổ biến.
