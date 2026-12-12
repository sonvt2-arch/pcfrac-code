# Vòng 13-V — SENT 3D (hex) khe hình học: Phát hiện 1 và 2 có lặp lại ngoài 2D? (ghi trước, 11/12/2026)

Điểm yếu cần vá: mọi ca của bài là 2D biến dạng phẳng. Ghi trước khi thấy bất kỳ số 3D nào của vòng này
(main lúc ghi: eb35b9c).

## Mã
- `code/benchmark_A3D.py` (tệp MỚI) = chép `code/benchmark_P3d.py` (vòng 8-P, hex Q1, Amor 3D, staggered/bộ giải/phản lực/t
  như benchmark_A.py; tệp P3d không đổi) + thêm: `--notch geom` (khe hình học đùn theo z, đúng cách dựng `_geom_build`:
  nhân đôi nút (i, nx/2, k), i < nx/2, bản sao y + 1e-8, mũi khía dùng chung, không đặt d = 1); `--hspace cg1nmax/cg1nmean`
  (chép nguyên khối `_psi_update` của benchmark_A.py, gộp ghost qua MPI, không phụ thuộc thứ tự); `--split amor3d` (= Amor 3D).
  `code/benchmark_A.py` KHÔNG sửa → không cần hồi quy.
- Thử khói cục bộ (DOLFINx stable, ảnh ghcr): 3 bước đầu đàn hồi nx20 nz2 khe hình học, cả 4 sơ đồ, F 3D/t trùng 2D amor3d tới 4 chữ số
  (1,4484 / 2,8967 / 4,3451 N/mm).
- Bậc cầu phương UFL ước lượng: a_u 6 (2D) / 7 (3D), dạng hư hỏng dg0 4/5 → cùng số điểm Gauss mỗi phương (4 và 3);
  cg1* 5/6 (3 vs 4 điểm/phương) — cả hai tích phân đúng đa thức bậc ≤ 3/phương.
- Workflow `.github/workflows/vong13-V.yml` (sinh bởi `sinh_workflow.py`, 6 chặng nối qua `--ckpt/--resume`), danh sách
  `.github/vong13-V.json`. Kết quả ghi vào `ket-qua/2026-12-11-vong13-V/chay/`.

## Chi phí (đo trước, quyết định lưới)
Vòng 8-P: hex nx100 nz2 (khía hàng nút) 4 nhân: dg0 ≈ 10,6 h (12 105 vòng staggered), cg1 ≈ 26 h (31 302 vòng).
Cục bộ: nx100 nz2 ≈ 13 s/bước đàn hồi 1 nhân, 4,6 s 4 nhân. Vì vậy: nx200 chỉ đi được với **nz = 1**.

## Ca (args chung = KB/KP_*_geo: AT2, ℓ 0,01, E 210000, ν 0,3, Gc 2,7, clamp, n1 100, u1 0,001, 800 bước, umax 0,008, `--notch geom`,
`--split amor3d`; tự dừng khi tải < 25 % đỉnh)
| nhóm | tag | lưới | z | nhân |
|---|---|---|---|---|
| 3D biến dạng phẳng (chính) | V3_{dg0,cg1,cg1nmax,cg1nmean}_nx100_nz2_n4 | 100×100×2 hex, t = 0,02 | u_z = 0 hai mặt z | 4 |
| 3D biến dạng phẳng (chính) | V3_{…}_nx200_nz1_n4 | 200×200×1 hex, t = 0,005 | u_z = 0 hai mặt z | 4 |
| 3D mặt tự do (kèm) | V3F_{dg0,cg1nmax}_nx100_nz2_n4 | 100×100×2, t = 0,02 = 2ℓ | mặt z tự do (u_z = 0 chỉ trên cạnh y = 0, z = 0) | 4 |
| 2D đối chứng | V2_{dg0,cg1,cg1nmax,cg1nmean}_nx100_n1, V2_cg1_nx100_n4, V2_cg1_nx200_{n1,n4} | Q1 | biến dạng phẳng | 1/4 |
2D nx200 dg0/cg1nmax/cg1nmean (amor3d, 1 nhân) dùng lại vòng 12-P: KP_* = 768,09 / 638,42 / 714,03 N/mm
(`ket-qua/2026-11-24-vong11-D/A_KP_*_n1.log`). Tham chiếu amor 2D (11-A, nx200): θ 6ℓ cg1 −37,81°, dg0 −0,03°.

Lý do nz: nx100 nz2 → lát giữa z = t/2 có nút trong với 8 phần tử kề (cấu hình khác 2D thật sự cho sơ đồ ghi đè);
nx200 nz1 vì chi phí (mọi nút nằm trên mặt z, 4 phần tử kề như 2D, thứ tự duyệt phần tử 3D). Ghi chú lý thuyết (kỳ vọng ghi trước):
với u_z = 0 hai mặt và lưới đùn đều, bài toán rời rạc của dg0/cg1nmax/cg1nmean (không phụ thuộc thứ tự) có nghiệm bất biến theo z
và TRÙNG bài toán 2D Q1 → kỳ vọng e_3D = e_2D tới sai số bộ giải (vòng 8-P khía hàng nút: DG0 3D 1135,30 vs 2D 1135,16).
Phép thử có thông tin thật là cg1 (thứ tự ghi 3D, MPI 4 nhân) và ca mặt tự do.

## Đo (không đổi sau khi thấy số)
- F_max = cực đại |F| trong loaddisp bằng `code/tai_khoi_nut.py`; 3D: F = phản lực tổng / t (N/mm).
- θ = cột "goc TB" dòng Λ = 6ℓ (0,0600) của `code/measure_kink.py --ell 0.01 --dmin 0.2 --x0 0.60 --ve` trên **lát giữa**
  (xdmf `damage_AT2_ell0.01` do benchmark_A3D ghi: lớp nút k = nz//2 → nx100 nz2: z = t/2; nx200 nz1: z = 0). Báo kèm lát z = 0, z = t.
- e = (F_s − F_dg0)/F_dg0 cùng lưới, cùng chiều (DG0-3D cho 3D; DG0-2D amor3d cho 2D). |e| < 2 % khớp, > 5 % lệch, còn lại lẫn.

## Phán quyết (định trước)
- **Phát hiện 1 lặp lại** (mỗi lưới): |θ_cg1,3D| > 10° và |θ_dg0,3D| < 2°. Nếu |θ_dg0,3D| ≥ 2° → lưới đó "không kết luận".
- **Phát hiện 2 lặp lại** (mỗi lưới): e_3D(cg1nmax) < 0 (cùng dấu e_2D) và |e_3D − e_2D| ≤ 1,5 điểm %.
- Gộp hai lưới: đạt cả hai → "lặp lại"; một → "lặp lại một phần (phụ thuộc lưới)"; không lưới nào → "không lặp lại".
  Ca không xong (hết 6 chặng hoặc lỗi) không vào phán quyết; nếu chỉ còn một lưới thì phán quyết chỉ trên lưới đó, ghi rõ.
- Kèm (không vào phán quyết): cg1nmean cùng phép kiểm; F_dg0,3D/F_dg0,2D − 1; 2D cg1 n1 vs n4; ca mặt tự do: e_free(cg1nmax),
  θ_free, F_dg0,free/F_dg0,faces − 1. Không viết vào bản thảo.

## Theo dõi (thêm sau, không đổi nội dung trên)
- 11/12 14:50Z: run 48766743801 — 14/17 ca hỏng ngay bước đầu vì ảnh `dolfinx/dolfinx:stable` đã chuyển sang DOLFINx 0.12.0
  giữa chừng (`mesh.create_cell_partitioner` bị bỏ; mpirun 4 nhân lỗi `prte-rmaps-base:alloc-error`). Không có số nào từ các ca đó.
  Ghim ảnh vào digest 0.11.0.post0 đã ghi ở `ket-qua/MOI-TRUONG-anh-container.md`; chạy lại 14 ca bằng `.github/vong13-V-b.json`.
  Log hỏng chuyển vào `chay/that-bai-dolfinx0.12/`. Ba ca chạy trên 0.11 (V2_cg1_nx100_n1, V2_cg1_nx200_n4 xong; V3F_cg1nmax
  đang chạy) giữ nguyên. Ca, args, cách đo, phán quyết không đổi.
- 12/12 00:55Z: V3F_cg1nmax (run 48766743801, chặng 1 trên 0.11 tới bước 462) — chặng 2 của run cũ lại kéo ảnh `stable` = 0.12 → EXIT=1.
  Huỷ run 48766743801 (chỉ còn ca này); chạy lại V3F_cg1nmax từ đầu trên ảnh ghim (`.github/vong13-V-c.json`). Log cũ ở `that-bai-dolfinx0.12/`.
