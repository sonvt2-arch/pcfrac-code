# Vòng 11-H — tách nhân tố lưới và số nhân MPI (điểm yếu #13), ghi trước, 08/12/2026

Câu hỏi: các ca cực đại nút (cg1nmax) / trung bình nút (cg1nmean) ở nx200/nx400 chạy 1 nhân, ở nx800 chạy 4 nhân.
Xu thế theo lưới có thể lẫn với ảnh hưởng của số nhân (phân hoạch MPI → H dùng chung ở nút biên phân hoạch,
thứ tự giải lặp). Kiểm: cùng lưới nx400, so n1 với n4.

## Ca
- DG0: ĐÃ CÓ `ket-qua/2026-11-17-vong11-A/A_KB_dg0_geo_nx400_n4.log` (args như KB_dg0_geo_nx400_n1, 4 nhân,
  EXIT=0, "2 of 565 steps had a failed damage solve") → không chạy lại, dùng `loaddisp_KB_dg0_geo_nx400_n4.txt`,
  `goc_KB_dg0_geo_nx400_n4.txt`.
- Chạy mới (`.github/chay-noi-vong11-H.json`, workflow `chay-noi-11D.yml`, log vào `ket-qua/2026-11-24-vong11-D` — chấp nhận như 11-F):
  - KH_cg1nmax_geo_nx400_n4: args như KB_cg1nmax_geo_nx400_n1 (`chay-noi-vong11-A-geo400.json`), 4 nhân, `--do-B B_KH_cg1nmax_geo_nx400_n4`.
  - KH_cg1nmean_geo_nx400_n4: tương tự với `--hspace cg1nmean`.
- Đối chứng n1: KB_{dg0,cg1nmax,cg1nmean}_geo_nx400_n1 (`ket-qua/2026-11-17-vong11-A`).
- Chuỗi cạn mà chưa qua đỉnh → kích hoạt lại cùng `ds`.

## Đo (không đổi sau khi thấy số)
- F_init (δ 0,10) và F_max: `code/tai_khoi_nut.py`; θ 6ℓ: `code/measure_kink.py --ell 0.01 --dmin 0.2 --x0 0.60 --ve`.
- Từng cặp cùng lưới: r = |F_n4 − F_n1|/F_n1 (dùng F_max; F_init báo kèm):
  r < 1 % "số nhân không ảnh hưởng"; r > 2 % "có ảnh hưởng"; 1–2 % "lẫn".
- θ: |θ_n4 − θ_n1| < 2° "khớp", ngược lại "lệch".
- Ca không xong: báo, không vào phán quyết. Không viết vào bài báo.
