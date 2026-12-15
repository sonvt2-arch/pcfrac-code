# Vòng 13-S — kết quả: tải chu kỳ (15/12/2026)

Ghi trước: `GHI-TRUOC.md` (không đổi; có mục "Theo dõi" thêm sau). Khe hình học AT2 amor nx200, 1 nhân, args KB_*_geo_n1
+ `--duong-tai u_A,0,50` (tăng tới u_A = u_đỉnh đơn điệu − 0,03 µm, dỡ về 0 trong 50 bước, tải lại về u_A trong 50 bước,
tiếp đường cũ). Run 48884108113 (dolfinx v0.11.0); mọi ca EXIT=0, qua đỉnh và gãy (cg1 chạy 2 chặng --resume).
Tệp: `A_*.log`, `loaddisp_*.txt`, `goc_*.txt` (chép từ `ket-qua/2026-11-24-vong11-D`), `hoi-quy/`.
F_cyc = F_max của `code/tai_khoi_nut.py` (cột F_init của công cụ bắt nhầm lần dỡ tải làm "sụt" nên không dùng).

| ca | u_A (mm) | d_tip trước dỡ → tại u=0 → sau tải lại | a (mm) trước → u=0 → sau | F(u_A) sau/trước − 1 | F_cyc (N/mm) | Δ_cyc so đơn điệu | e_cyc so DG0 | e₀ đơn điệu | Δe | θ 6ℓ |
|---|---|---|---|---|---|---|---|---|---|---|
| S13_CY_dg0 | 5,91e-3 | 0,15334 → 0,15334 → 0,15334 | 0,04086 → 0,04086 → 0,04086 | 0,000 % | 768,10 | 0,000 % | — | — | — | −0,03° |
| S13_CY_NH_dg0 (`--khong-lich-su`) | 5,91e-3 | 0,15304 → 0,15304 → 0,15304 | 0,04072 → 0,04072 → 0,04072 | 0,000 % | 768,55 | 0,000 % (so M12A_NH) | +0,06 % | — | — | 0,01° |
| S13_CY_cg1 (ghi đè) | 5,67e-3 | 0,14629 → 0,14629 → 0,14629 | 0,03893 → 0,03893 → 0,03893 | 0,000 % | 739,42 | 0,001 % | −3,73 % | −3,73 % | 0,00 | −37,81° (đơn điệu KB_cg1: −37,81°) |
| S13_CY_cg1nmax | 4,80e-3 | 0,10498 → 0,10498 → 0,10498 | 0,02497 → 0,02497 → 0,02497 | 0,000 % | 638,44 | 0,000 % | −16,88 % | −16,88 % | 0,00 | 0,00° |
| S13_CY_cg1nmean | 5,44e-3 | 0,13300 → 0,13300 → 0,13300 | 0,03362 → 0,03362 → 0,03362 | 0,000 % | 714,08 | 0,000 % | −7,03 % | −7,03 % | 0,00 | 0,00° |

Kiểm thêm (không trong ghi trước, chỉ để hiểu): bỏ 100 dòng dỡ/tải lại khỏi loaddisp chu kỳ thì đường còn lại trùng đường
đơn điệu tương ứng (KB_*, M12A_NH_dg0) cùng số dòng; tới đỉnh max|ΔF| ≤ 1,2e-6 N/mm, max|Δd_tip| ≤ 5e-9 (mức dung sai bộ
giải). Chu kỳ dỡ–tải lại hoàn toàn đàn hồi: không phát triển hư hỏng, không "liền" vết nứt, không để lại dấu vết nào.

## Phán quyết (theo GHI-TRUOC)
- G1 (không lịch sử → d giảm khi dỡ, tải lại sai): **BÁC BỎ** — δd_NH = 0 (≤ 1e-6), F_cyc NH/F_cyc dg0 − 1 = +0,06 %
  (< 2 %) → "lịch sử thừa khi có ràng buộc d ≥ d_cũ, cả dưới tải chu kỳ". Lý do (đúng như dự đoán từ mã): bài hư hỏng giải
  VI với cận dưới d ≥ d_cũ; khi dỡ, H := ψ0+ → 0 nhưng cận dưới giữ d; khi tải lại tới u_A, H_max cho lại đúng d_cũ.
- Chu kỳ đổi đỉnh: **không**, cả 5 ca (|Δ_cyc| ≤ 0,001 %).
- G2 (cg1 ghi đè lệch thêm): **BÁC BỎ** — Δe_cg1 = 0,00 điểm % ("không lệch thêm"); góc lệch −37,81° của cg1 có sẵn
  từ đơn điệu, không do chu kỳ.
- G3 (cg1nmax/cg1nmean giữ dấu e): **ĐÚNG** — "giữ dấu và độ lớn" (Δe = 0,00 cả hai).
- Không ca nào không xong. Giới hạn: chỉ nx200; chỉ dỡ về u = 0 (kéo, không nén); kết luận chỉ cho mô hình có cận dưới VI
  d ≥ d_cũ. Ca chu kỳ CHƯA khiến H làm việc: dưới ràng buộc bất thuận nghịch trực tiếp trên d, trường lịch sử H là thừa
  với AT2 + amor ở cả tải đơn điệu lẫn chu kỳ. Muốn H tạo khác biệt cần bỏ cận dưới VI (sơ đồ chỉ-lịch-sử kiểu Miehe 2010),
  là việc của vòng khác.

## Đề xuất cho bài (một câu)
Với ràng buộc bất thuận nghịch d ≥ d_cũ đặt thẳng vào bộ giải, một chu kỳ dỡ hoàn toàn rồi tải lại sát đỉnh để đường
tải–chuyển vị trùng đường đơn điệu tới 1e-6 N/mm ở mọi nơi lưu H (DG0, cg1, cg1nmax, cg1nmean) và cả khi bỏ hẳn max theo
thời gian, nên độ lệch tải của các sơ đồ nút (−3,7 %, −16,9 %, −7,0 %) không phụ thuộc lịch sử tải mà chỉ do điểm đánh
giá không gian của ψ0+.
