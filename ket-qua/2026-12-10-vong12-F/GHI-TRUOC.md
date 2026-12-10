# Vòng 12-F — GHI TRƯỚC (2026-12-10, trước khi chạy)

## Câu hỏi
Ba ca nx800 của 11-D (quad/cg1l2/cg1avg: −1,30/−1,44/+0,29 % so DG0) bị đổi trần vòng bộ giải hư hỏng 200→40 giữa chừng.
Chạy sạch từ đầu với `--dmaxit 40` (đúng điều kiện KM_dg0_geo_nx800_n4, 2026-11-17-vong11-A, mặc định dmaxit = 40) thì
F_max của ba cách lưu H có khớp DG0 (716,74 N/mm) không?

## Ca (tệp .github/chay-noi-vong12-F.json; args y hệt chay-noi-vong11-D-800b.json, chỉ đổi tag KD_→KL_)
Chung: `--model AT2 --ell 0.01 --grip clamp --split amor --sharpnotch --E 210000 --nu 0.3 --Gc 2.7 --n1 100 --u1 0.001 --load tension --steps 800 --umax 0.008 --nx 800 --notch geom --maxbad 100000 --dmaxit 40 --dung-tip 100`, 4 nhân.
- KL_quad_geo_nx800_n4: `--hspace quad --do-B B_KL_quad_geo_nx800_n4`
- KL_cg1l2_geo_nx800_n4: `--hspace cg1l2 --do-B B_KL_cg1l2_geo_nx800_n4`
- KL_cg1avg_geo_nx800_n4: `--hspace cg1avg --do-B B_KL_cg1avg_geo_nx800_n4`
Không dùng điểm kiểm cũ (tag mới, ket-qua/diem-kiem không có ck_KL_*). Không sửa mã.

## Lệnh chạy / đo
Workflow `chay-noi-11D.yml` với `ds=.github/chay-noi-vong12-F.json` (8 chặng × 320 phút; cạn chưa qua đỉnh → tải artifact ck11d-KL_* vào ket-qua/diem-kiem và kích hoạt lại).
Đo: `PEAK LOAD` trong A_KL_*.log; θ bằng `code/measure_kink.py --ell 0.01 --dmin 0.2 --x0 0.60 --ve` (workflow tự chạy); tải khối nút `code/tai_khoi_nut.py` nếu cần.

## Ngưỡng và phán quyết định trước
e = (F_max − 716,74)/716,74 với mỗi ca.
- |e| < 2 % → KHỚP; |e| > 5 % → LỆCH; còn lại → LẪN.
- Cả ba KHỚP → "quad/cg1l2/cg1avg khớp DG0 ở nx800 với điều kiện sạch; kết luận 11-D giữ nguyên".
- Có ca LỆCH → kết luận 11-D cho ca đó bị bác, báo số sạch thay thế.
- Báo cạnh số 11-D (707,41/706,44/718,85) và chênh sạch − 11-D.
