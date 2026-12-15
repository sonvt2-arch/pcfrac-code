# Vòng 12-P — kết quả (đo theo GHI-TRUOC.md)

Hồi quy: ĐẠT (run 48619466588: dg0, cg1nmax trùng từng byte; khói amor3d EXIT=0) → `--split amor3d` đã gộp main.
Chạy: nx200 run 48631757347 chặng 1; nx400 chặng 1 run 48631757347 + tiếp từ điểm kiểm run 48884328078 (dolfinx v0.11.0, cùng phân hoạch crc acdbb88e).
Log/loaddisp: `ket-qua/2026-11-24-vong11-D/*KP_*`. F_max bằng `code/tai_khoi_nut.py` (F_init δ 0,10 = F_max ở cả 6 ca).

| lưới | sơ đồ | F_max amor3d | e amor3d | e amor (11-A) | Δe (điểm %) | θ 6ℓ | phán quyết |
|---|---|---|---|---|---|---|---|
| nx200 | DG0 | 768,09 | — | — (768,10) | — | 0,01° | — |
| nx200 | cực đại nút | 638,42 | −16,88 % | −16,88 % | −0,00 | 0,00° | bền |
| nx200 | trung bình nút | 714,03 | −7,04 % | −7,03 % | −0,01 | −0,02° | bền |
| nx400 | DG0 | 733,41 | — | — (733,41) | — | 0,02° | — |
| nx400 | cực đại nút | 632,46 | −13,76 % | −13,76 % | −0,00 | 0,00° | bền |
| nx400 | trung bình nút | 694,28 | −5,34 % | −5,33 % | −0,01 | 0,00° | bền |

F_max DG0 hai phép tách: nx200 768,10 (amor) / 768,09 (amor3d), −0,001 %; nx400 733,41 / 733,41, 0,000 %.
Thứ hạng DG0 > trung bình nút > cực đại nút giữ ở cả hai lưới.

**Phán quyết chung: BỀN** — cả 4 |Δe| ≤ 0,01 điểm % (< 1) và thứ hạng giữ. Lý do vật lý: khi tr ε > 0 hai phép tách cho cùng ψ+ (năng lượng toàn phần); chúng chỉ khác ở vùng nén, vùng này không điều khiển nứt trong khe kéo.

Đề xuất cho bài: Độ hụt tải đỉnh của đánh giá tại nút và thứ hạng sơ đồ không phụ thuộc phép tách: Amor 2D (K = λ+μ) và Amor 3D biến dạng phẳng (K = λ+2μ/3, ε_zz = 0) cho F_max và độ hụt trùng nhau tới 0,01 điểm %, nên kết quả 2D so sánh trực tiếp được với chạy hex.
