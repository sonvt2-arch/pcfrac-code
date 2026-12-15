# Vòng 12-B — kết quả (đo theo GHI-TRUOC.md)

Mã `--notch round` gộp main qua hồi quy lần 3 (run 48633191500): 4 đường cũ trùng từng byte, khói 1/2 nhân EXIT = 0,
"NOTCH DOFS = 0 --notch round". Mọi log ca chính in dòng đó. Ca chạy: run 48633195760 (nx200; nx400 ρ2ℓ chặng 1) và
48884432172 (nx400 ρ2ℓ chạy tiếp từ điểm kiểm; nx400 ρ5ℓ `_mb`), cả hai trên dolfinx 0.11 (digest sha256:2ae4bfbc0d90 /
ảnh ghim v0.11.0). Ba ca nx400 ρ5ℓ đầu (không `_mb`) dừng ở giai đoạn đàn hồi vì maxbad, không dùng (Bổ sung 3).
Log/loaddisp/goc: `ket-qua/2026-11-24-vong11-D/*KRB_*`. Lệnh đo: `code/tai_khoi_nut.py`; θ 6ℓ từ `goc_<tag>.txt`
(`measure_kink.py --ell 0.01 --dmin 0.2 --x0 0.60 --ve`, trung bình / độ lệch chuẩn). Mọi ca có sụt tải, F_init = F_max.

| ρ | lưới | F_max DG0 | F_max cg1nmax | e cg1nmax | phán quyết cg1nmax | F_max cg1nmean | e cg1nmean | θ 6ℓ DG0 / nmax / nmean |
|---|---|---|---|---|---|---|---|---|
| 2ℓ | nx200 | 706,37 | 645,27 | −8,65 % | lệch | 704,00 | −0,34 % | −0,04/0,13° · 0,00/0,00° · 0,00/0,00° |
| 2ℓ | nx400 | 692,08 | 653,51 | −5,57 % | lệch | 691,72 | −0,05 % | 0,01/0,25° · −0,01/0,01° · 0,00/0,01° |
| 5ℓ | nx200 | 764,62 | 734,70 | −3,91 % | lẫn | 768,88 | +0,56 % | 0,03/0,06° · 0,22/0,47° · 0,15/0,65° |
| 5ℓ | nx400 | 757,62 | 738,01 | −2,59 % | lẫn | 759,49 | +0,25 % | −0,17/0,28° · 0,05/0,08° · −0,14/0,24° |

F tính bằng N/mm; e = (F_max(H) − F_max(DG0))/F_max(DG0), cùng ρ và lưới. Đối chiếu khe hình học (11-A): e cg1nmax
−16,88 % (nx200), −13,76 % (nx400); DG0 khe 768,10 / 733,41 (F_∞ 701,32) — DG0 khía 2ℓ thấp hơn DG0 khe 8,0 % / 5,6 %.

## Phán quyết (định trước, ρ = 2ℓ, hai lưới)
Cả hai lưới **lệch** (−8,65 %, −5,57 %) → **không chỉ do kỳ dị**. Hiệu ứng cực đại nút tồn tại ở khía tròn không kỳ dị:
khía làm chênh lệch giảm khoảng một nửa so với khe (−16,88 → −8,65 %, −13,76 → −5,57 %) và giảm tiếp khi ρ tăng
(5ℓ: −3,91 / −2,59 %, "lẫn") và khi làm mịn lưới; trung bình nút khớp DG0 (|e| ≤ 0,56 %) ở mọi ca.

Đề xuất cho bài: Cực đại nút hạ tải đỉnh dưới DG0 cả ở khía tròn ρ = 2ℓ không kỳ dị (−8,65 % nx200, −5,57 % nx400), nên
hiệu ứng là thiên lệch của toán tử cực đại nút trước gradient ứng suất dốc, được điểm kỳ dị khuếch đại (khe: −16,88 / −13,76 %),
không phải hệ quả riêng của điểm kỳ dị; trung bình nút khớp DG0 trong 0,6 % ở mọi hình học.
