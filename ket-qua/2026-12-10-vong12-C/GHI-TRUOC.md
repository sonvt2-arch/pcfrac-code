# Vòng 12-C — bài toán thứ hai: SENS cắt trên khe hình học, ghi trước, 10/12/2026

Câu hỏi chính: cực đại nút (cg1nmax) có hụt tải ở SENS cắt như ở kéo (−16,9/−13,8 % ở nx200/400) không?
Phụ: trung bình nút (cg1nmean), quad, cg1 (ghi đè) so DG0 ở nx200 và nx400, về tải và hướng nứt θ.

## Ca đã có (vòng 11-D, `ket-qua/2026-11-24-vong11-D`, nx200, 1 nhân, xong, không chạy lại)
KD_S_dg0/cg1/cg1nmax/quad_geo_n1: F_max 405,09 / 431,24 / 318,08 / 400,07; θ 6ℓ (do_sens_pca) −51,24 / −78,61 / −44,95 / −48,33.

## Ca chạy mới (`.github/chay-noi-vong12-C.json`, workflow `chay-noi-11D.yml`, log vào `ket-qua/2026-11-24-vong11-D`)
Args giống hệt KD_S_* (AT2, ℓ 0,01, --load shear --steps 2000 --umax 0,02, --notch geom --dung-tip 100), chỉ đổi --hspace/--nx:
- L12C_S_cg1nmean_geo_nx200_n1 (nx200, 1 nhân).
- L12C_S_{dg0,cg1,cg1nmax,cg1nmean,quad}_geo_nx400_n4 (nx400, 4 nhân; 11-H: n1 = n4).
Không sửa mã (mọi --hspace đã có trên main) → không cần hồi quy. Chuỗi cạn chưa qua đỉnh → tải ck11d-<tag> vào ket-qua/diem-kiem, kích hoạt lại.

## Đo (không đổi sau khi thấy số)
- Tải: `code/tai_khoi_nut.py` trên loaddisp; dùng F_max (F_init δ 0,10 báo kèm). e = (F_X − F_DG0)/F_DG0, cùng lưới.
  |e| < 2 % khớp; |e| > 5 % lệch; còn lại lẫn.
- θ: `code/do_sens_pca.py X.xdmf DG0.xdmf --ell 0.01` (thước đo 9-R như 11-D mục D), θ 6ℓ; |Δθ| = |θ_X − θ_DG0|:
  < 5° không lệch; > 10° có độ lệch; còn lại lẫn. Hausdorff báo kèm. measure_kink (khung kéo) không dùng cho SENS.
- Phán quyết câu hỏi chính (định trước): cg1nmax "hụt tải ở SENS như ở kéo" nếu e < −5 % ở CẢ hai lưới;
  "không hụt" nếu |e| < 2 % ở cả hai; còn lại "lẫn". Báo thêm chiều xu thế |e| nx200→nx400 (giảm = hội tụ về DG0 như kéo).
- Ca không xong: báo, không vào phán quyết. Không viết vào bản thảo.

## Nhật ký chạy (không đổi phép đo)
- 11/12: run 48601694734 (chay-noi-11D.yml) chặng 1 xong (bước 657–955); chặng 2 hỏng ngay khi khởi động vì thẻ
  `dolfinx:stable` chuyển sang v0.12 (mpirun prte alloc-error / thiếu create_cell_partitioner) → hủy run;
  chạy tiếp từ artifact ck11d-L12C_* bằng `chay-noi-12A.yml` (ghim dolfinx v0.11.0, tu_run=48601694734), run 48835136218.
