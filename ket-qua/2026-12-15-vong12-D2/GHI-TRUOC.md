# Vòng 12-D2 — nx400 tam giác chạy lại (ghi trước, 15/12/2026, trước khi chạy đủ)

Câu hỏi giữ nguyên vòng 12-D (`ket-qua/2026-12-10-vong12-D/GHI-TRUOC.md`): độ hụt tải của cực đại nút (cg1nmax) so DG0 trên
lưới tam giác P1 crossed, khe hình học, kéo, nx400 — có còn cùng dấu, cùng bậc với tứ giác nx400 (−13,76 %)?

## Nguyên nhân hỏng ở 12-D (đọc log, không chạy thêm)
`ket-qua/2026-11-24-vong11-D/A_TD_*_nx400.log`, `A_TD2_*_nx400.log`: các bước hỏng là SNES=-5 (DIVERGED_MAX_IT) của bài toán
hư hỏng, rải rác từ bước 80 (u = 8e-4, H/Hc = 0, d_tip ≤ 0,007, còn đàn hồi), dù trần 40 hay 200 vòng: số bước hỏng như nhau
(21/142) → không phải thiếu vòng lặp mà là phần dư dừng ở sàn làm tròn trên lưới mịn, trên `snes_atol` 1e-10 (cùng chẩn đoán
vòng 11-A với nx800 tứ giác, ghi ở help của `--maxbad`). Bước hỏng KHÔNG hoàn tác d (giữ lặp cuối, vẫn kẹp d_old ≤ d ≤ 1);
run dừng chỉ vì vượt `--maxbad` 20. Bước tải đầu không phải nguyên nhân (bước 1–79 đều hội tụ; hỏng xuất hiện muộn, rải rác);
điều kiện đầu d = 0 như nx200 (không hỏng bước nào).

## Sửa (ít nhất, chỉ tham số chạy, không đổi mã/mô hình)
`--maxbad 100000` (như tiền lệ 11-A geo800: `.github/chay-noi-vong11-A-geo800.json`), bỏ `--dmaxit 200` (trở về mặc định 40,
vì 200 không đổi gì mà chậm hơn). Không sửa `code/benchmark_A.py` → không cần hồi quy.
Ca: `.github/chay-noi-vong12-D3.json`, tag TD3_{dg0,cg1nmax,cg1nmean}_trigeo_nx400 — args như TD2_* trừ hai thay đổi trên.
Cả DG0-tri nx400 chạy lại cùng cấu hình (mẫu số của e_tri). Workflow `chay-noi-11D.yml` (dolfinx v0.11.0), 4 nhân, log vào
`ket-qua/2026-11-24-vong11-D`.

## Đo (không đổi sau khi thấy số; như 12-D)
- F_init (δ 0,10), F_max: `code/tai_khoi_nut.py`; θ 6ℓ: `code/measure_kink.py --ell 0.01 --dmin 0.2 --x0 0.60 --ve` (báo kèm).
- e_tri = (F_max − F_max,DG0-tri-nx400)/F_max,DG0-tri-nx400. e_quad nx400: cg1nmax −13,76 %, cg1nmean −5,33 %.
- (A): |e| < 2 % khớp, > 5 % lệch, còn lại lẫn. (B) "cùng dấu, cùng bậc" ⇔ sign(e_tri) = sign(e_quad) và 0,5 ≤ e_tri/e_quad ≤ 2.
- Phán quyết nx400 (cg1nmax): "KHÔNG gắn với tứ giác" nếu (A) lệch/lẫn và (B) cùng dấu cùng bậc; "GẮN với tứ giác" nếu (A) khớp;
  còn lại "lẫn". Kết luận chung với nx200 (12-D: KHÔNG gắn): cùng → giữ; khác → "lẫn (phụ thuộc lưới)".
- cg1nmean báo kèm. Báo số bước hỏng mỗi ca và bao nhiêu bước hỏng trước đỉnh; ca không qua đỉnh vỡ (chương trình in
  "NOT A FRACTURE PEAK") không vào phán quyết. Không viết vào bài báo.
