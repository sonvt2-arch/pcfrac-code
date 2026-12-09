# Vòng 11-I — độ bền lưới của kết luận WU (ghi trước, 08/12/2026)

Tiền đề: KIEM-THANG-WU.md — thang lực WU đúng (F ≈ ft·b/√(1−ν²) = 1,83 N/mm), nên làm tiếp.
Câu hỏi: kết luận 11-E (WU nx200: cg1nmax −1,41 %, cg1nmean −0,41 % "khớp" DG0; θ 6ℓ dg0 +32,9°, cg1nmax +1,9°, cg1nmean −33,4°) có giữ ở nx400 không?

## Mã / chạy
Không sửa mã. Danh sách `.github/chay-noi-vong11-I.json`; workflow `chay-noi-11D.yml` (input `ds`) — như 11-E, log/kết quả ghi vào `ket-qua/2026-11-24-vong11-D/` (A_/B_/goc_/loaddisp_<tag>), chấp nhận.
Ca: KI_WU_{dg0,cg1nmax,cg1nmean}_geo_nx400_n1 — args **y hệt** KE_WU2_<hspace>_geo_n1 (`chay-noi-vong11-E.json`), chỉ đổi `--nx 200 → 400` và tên `--do-B B_<tag>`.
Chuỗi cạn chặng mà chưa qua đỉnh / chưa "fracture peak confirmed" thì nối (`--resume`).

## Đo (quy tắc ghi trước, không đổi sau khi thấy số)
- F_init (δ 0,10) và F_max: `code/tai_khoi_nut.py`. e = (F − F_DG0)/F_DG0 so KI_WU_dg0 nx400 (cùng lưới): |e| < 2 % "khớp", > 5 % "lệch", còn lại "lẫn".
- θ 6ℓ: `code/measure_kink.py --ell 0.01 --dmin 0.2 --x0 0.60 --ve`.
- Độ bền lưới (đọc kèm, không thêm ngưỡng mới cho F): phán quyết "khớp/lệch/lẫn" của mỗi ca nx400 so với nx200; F_max nx400 so nx200 cùng hspace báo % (kỳ vọng thô ~1,83 N/mm).
- θ: báo dấu và độ lớn nx200 → nx400 cho từng ca; dùng luật đọc góc của 11-A: "nghiêng" nếu |θ| > 10°, "thẳng" nếu < 2°. Ghi rõ nếu dấu θ dg0/cg1nmean đổi (dấu hiệu chọn nhánh do bài toán bền, xem KIEM-THANG-WU cảnh báo 1).
- Ca không xong: báo, không vào phán quyết. Không viết vào bài.

## Theo dõi
- 08/12: ghi trước; kích hoạt run.
- 08/12 18:35: kích hoạt run 48131992657 (chay-noi-11D.yml, ds=.github/chay-noi-vong11-I.json), 3 ca chặng 1.
- 09/12 00:07: chặng 1 xong. cg1nmean xong (EXIT=0, peak confirmed, step 774). dg0 (step 133, u 0,074) và cg1nmax (step 216, u 0,25) hết giờ chặng 1 (EXIT=124), đang chạy chặng 2 trong cùng run.
- 09/12 05:38: cg1nmax xong chặng 2 (EXIT=0, peak confirmed, step 796). dg0 hết chặng 2 ở step 490 (u 0,84, F 1,42 — đã qua đỉnh, chưa đủ sụt 60 %), đang chặng 3. Chờ dg0 để phán quyết.
- 09/12 11:09: dg0 hết chặng 3 ở step 772 (u 1,44, F 0,53, a 0,61), chưa 'peak confirmed'; chặng 4 tự chạy trong cùng run.
- 09/12 13:10: dg0 xong chặng 4 (step 783, EXIT=0). Run completed/success. Đã đo → KET-QUA.md.
