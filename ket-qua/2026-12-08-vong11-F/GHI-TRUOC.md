# Vòng 11-F — đánh giá tại nút KHÔNG chia sẻ (`--hspace dg1nut`), khe hình học (ghi trước, 08/12/2026)

Câu hỏi: cực đại nút (cg1nmax) và trung bình nút (cg1nmean) cho tải đỉnh thấp hơn DG0 (nx200: −16,88 % / −7,03 %;
nx400: −13,76 % / −5,33 %; DG0 768,10 / 733,41 N/mm, `ket-qua/2026-11-17-vong11-A`). Chúng khác DG0 ở hai điểm:
(i) ψ0+ đánh giá tại nút thay vì tâm phần tử, (ii) một giá trị ở nút dùng chung giữa các phần tử. `dg1nut` giữ (i), bỏ (ii).

## Mã
`code/benchmark_A.py --hspace dg1nut`: V_H = DG1 (trên tứ giác là DQ1), bậc tự do tại 4 nút của TỪNG phần tử,
không dùng chung. ψ0+ đánh giá tại điểm nội suy của V_H (= nút của từng phần tử) bằng nhánh mặc định
`psi_fn.interpolate(psi_expr)`; H = max(H, ψ0+) điểm-điểm (đường cập nhật chung). Số hạng g(d)H dùng `ufl.dx` mặc định:
ước lượng bậc của UFL cho g'(d)·H·q là 1+1+1 = 3 mỗi hướng, đúng bằng bậc đa thức nên tích phân chính xác.
Các đường cũ không đổi lệnh nào (chỉ thêm nhánh `elif` và lựa chọn mới).
Hồi quy: `.github/workflows/hoi-quy-dg1nut.yml` — mã cũ (6b28f62) vs mới, 40 bước, nx200 khe hình học, dg0 và cg1nmax,
so từng byte loaddisp và H-INVARIANT; kèm thử khói dg1nut 5 bước. Kết quả: `hoi-quy/ket-luan.txt`. Ca chính chạy song song để đỡ một vòng chờ; kết quả ca chính CHỈ dùng khi
cả hai TRÙNG TỪNG BYTE và thử khói EXIT=0 (không thì bỏ, sửa mã, chạy lại).

## Ca (ghi trước)
Danh sách `.github/chay-noi-vong11-F.json`, workflow `chay-noi-11D.yml` (ghi log vào `ket-qua/2026-11-24-vong11-D` — chấp nhận):
- KF_dg1nut_geo_n1: args như KB_dg0_geo_n1 (`chay-noi-vong11-A-tip.json`; đề giao ghi geo200 nhưng ca đó nằm ở tệp -tip) với `--hspace dg1nut`.
- KF_dg1nut_geo_nx400_n1: args như KB_dg0_geo_nx400_n1 (`chay-noi-vong11-A-geo400.json`) với `--hspace dg1nut`.
Chuỗi cạn mà chưa xong → kích hoạt lại cùng `ds`.

## Đo (không đổi sau khi thấy số)
- F_init (δ 0,10) và F_max: `code/tai_khoi_nut.py`; θ 6ℓ: `code/measure_kink.py --ell 0.01 --dmin 0.2 --x0 0.60 --ve`.
- e = (F − F_DG0)/F_DG0 cùng lưới: |e| < 2 % khớp, > 5 % lệch, còn lại lẫn.
- Phán quyết mỗi lưới, dùng F_max (F_init báo kèm; ở các ca tham chiếu hai số trùng nhau):
  - "điểm đánh giá góp phần chính": e < 0 (cùng dấu với TB nút), |e| ≥ 2 % và |e| ≥ ½|e_TBnút| (nx200: ≥ 3,52 %; nx400: ≥ 2,67 %).
    (Diễn giải "lệch cùng dấu" = không khớp và cùng dấu; chọn vì ngưỡng ½|e_TBnút| < 5 % nên đòi > 5 % sẽ mâu thuẫn với chính ngưỡng đó.)
  - "chia sẻ là nguyên nhân": |e| < 2 %.
  - còn lại: "lẫn".
- Kết luận chung: hai lưới cùng phán quyết thì lấy phán quyết đó; khác nhau → "lẫn (phụ thuộc lưới)". θ báo kèm, không vào phán quyết.
- Ca không xong: báo, không vào phán quyết. Không viết vào bài báo.

## Theo dõi
- 09/12 10h30 (session mẹ): KF nx400 chạy lại từ đầu ở chặng 3, 5 ("PHAN HOACH KHAC"): với dg1nut mỗi nút có 4 bậc tự do H trùng toạ độ,
  `_ck_remap` không ánh xạ được khi máy khác đổi thứ tự bậc tự do. Sửa `_H_xyz` (chỉ nhánh dg1nut): khoá điểm kiểm = toạ độ bậc tự do đẩy 1/4 về tâm
  phần tử của nó (duy nhất). Không đổi phép tính nào (chỉ khoá ghi/đọc điểm kiểm); các sơ đồ khác không đổi. Huỷ run 48008564077 (nx200 đã xong ở run đó),
  chạy lại riêng nx400 từ đầu: `.github/chay-noi-vong11-F2.json`. Quy tắc đo không đổi.
