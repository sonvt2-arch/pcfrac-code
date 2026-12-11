# Vòng 13-U — kết luận nơi lưu H có gắn với bộ giải staggered không? (ghi trước, 11/12/2026)

Điểm yếu: mọi kết quả dùng một bộ giải staggered (lặp đến hội tụ, max|Δg| < 1e-6, trần 200). Vòng này thay bằng
bộ giải **monolithic** và hỏi độ hụt tải e của cg1nmax (và cg1nmean, cg1l2) so DG0 có giữ không.

## Bộ giải (cờ mới `--bo-giai monolithic`, mặc định `staggered` không đổi lệnh nào)
- Newton ĐỒNG THỜI trên (u, d): hệ khối `NonlinearProblem([F_u, F_d], [u, d], kind="mpi")`, LU MUMPS, SNES
  `vinewtonrsls` với cận d_n ≤ d ≤ 1 (d_n = d đầu bước), u không chặn; line search `basic`; rtol = atol = 1e-9, ≤ 100 vòng.
- Phần dư: F_u = g(d) σ0(u):ε(v) (như cũ); F_d như cũ, với H = max(H_n, Π_S ψ0+(u_k)) **đánh giá lại ở mỗi lần tính
  phần dư** bằng chính `_psi_update` của không gian S. Nghiệm hội tụ vì vậy là CÙNG bài toán rời rạc (cùng nơi lưu H),
  chỉ khác đường tới nghiệm. Jacobian: đủ các khối J_uu, J_ud, J_dd; khối J_du lấy từ ∂/∂u của g'(d) ψ0+(u) tại điểm
  cầu phương (Π_S với cg1nmax không khả vi) → Newton không chính xác, vẫn hội tụ về cùng điểm bất động.
- Lý do chọn: (i) cận dưới d_n bằng vinewtonrsls là cách đã dùng ổn định cho bài hư hỏng ở main; (ii) giữ H đúng nơi lưu
  S trong phần dư thì câu hỏi "nơi lưu H" được kiểm trên đúng đối tượng; bỏ H (ψ0+(u) tại điểm cầu phương) sẽ xoá khác
  biệt giữa các S nên không trả lời được câu hỏi; (iii) điểm đầu Newton = dự đoán đàn hồi với d_n (tránh ψ giả ở biên).
- Bước monolithic không hội tụ: khôi phục đầu bước và **cứu** bằng vòng staggered cũ cho bước đó; log in `CUU step`,
  cuối log in tổng số bước cứu. Nếu có bước cứu trong cửa sổ đỉnh (F ≥ 0,95 F_max) ở ca nào → ca đó KHÔNG tính là
  "monolithic qua đỉnh"; khi đó chạy thêm staggered có gia tốc (over-relaxation ω = 1,5 trên d) và ghi rõ.

## Ca (SENT, khe hình học, AT2, nx200, 1 nhân)
Args = KB_*_geo_n1 bỏ `--do-B` (chẩn đoán, không đổi số): `--model AT2 --ell 0.01 --grip clamp --split amor --sharpnotch
--E 210000 --nu 0.3 --Gc 2.7 --n1 100 --u1 0.001 --load tension --steps 800 --umax 0.008 --nx 200 --hspace <S> --notch geom`.
- `U13_MO_<S>`: + `--bo-giai monolithic`, S ∈ {dg0, cg1nmax, cg1nmean, cg1l2}.
- `U13_ST_cg1l2`: staggered (tham chiếu cg1l2 cùng args chưa có ở khe hình học nx200).
- nx400: không chạy vòng này (chi phí LU MUMPS ~4× số bậc tự do × 800 bước vượt một chặng 6 giờ, không có chặng nối cho
  workflow này); ghi rõ là giới hạn.

## Tham chiếu staggered (vòng 11-A/12-M, cùng args)
F_max DG0 768,10; cg1nmax 638,44 (e_st = −16,88 %); cg1nmean 714,08 (e_st = −7,03 %) N/mm; cg1l2 từ `U13_ST_cg1l2`.

## Đo (không đổi sau khi thấy số)
- F_max bằng `code/tai_khoi_nut.py` trên loaddisp; e_S^mo = (F_S^mo − F_DG0^mo)/F_DG0^mo (DG0 CÙNG bộ giải);
  Δe = e_S^mo − e_S^st (điểm %). θ 6ℓ bằng `code/measure_kink.py --ell 0.01 --dmin 0.2 --x0 0.60 --ve` (báo kèm).
  Kèm: độ dịch F_max DG0 monolithic so 768,10; số bước cứu; số vòng Newton tại đỉnh.
- Ngưỡng chung của dự án vẫn áp cho e: |e| < 2 % khớp, > 5 % lệch, còn lại lẫn.

## Phán quyết (cg1nmax là chính; cg1nmean, cg1l2 báo kèm cùng quy tắc)
- **bền**: dấu e giữ và |Δe| ≤ 1 điểm %;
- **lẫn**: dấu giữ nhưng |Δe| > 1 điểm %;
- **đổ**: e đổi dấu.
Ca không xong / không qua đỉnh: báo, không vào phán quyết. Không viết vào bản thảo.

## Quy trình mã
Nhánh `vong13-U-monolithic` (chỉ THÊM 98+ dòng, không sửa dòng cũ). Workflow `.github/workflows/vong13-U.yml` gộp một run:
job hồi quy (main cũ vs nhánh, 40 bước, dg0 + cg1nmax, so từng byte loaddisp và H-INVARIANT; khói monolithic) và job chạy
5 ca bằng mã nhánh. Gộp main CHỈ khi hồi quy trùng từng byte.

## Theo dõi (thêm sau, không đổi nội dung trên)
- 11/12 12:21Z: hồi quy run 48762676170 TRÙNG TỪNG BYTE (dg0, cg1nmax), khói monolithic EXIT=0 → gộp main (04c964b, chỉ thêm 98 dòng).
- 11/12 16:30Z: thẻ `dolfinx:stable` đổi sang bản mới giữa run (mất `mesh.create_cell_partitioner`) → 4/5 ca EXIT=1 ngay khi
  dựng lưới; chỉ U13_MO_cg1nmean chạy (ảnh cũ). Ghim digest 0.11.0.post0 (như `MOI-TRUONG-anh-container.md`), chạy lại 4 ca:
  run 48824567197. Không đổi ca, args, cách đo hay phán quyết.
- 11/12 21:10Z (trước khi có cg1nmax monolithic): U13_MO_dg0 có bước cứu 584–594 (SNES=−5, hết 100 vòng) TRONG cửa sổ
  đỉnh (F 760→768) → theo quy tắc trên DG0 không tính "monolithic qua đỉnh". Kích hoạt dự phòng đã ghi: cờ mới
  `--bo-giai stag-omega --omega 1.5` (d_{k+1} = clip(d_k + ω(d̃ − d_k), d_n, 1), d̃ giải với cận dưới d_n; H = max(H_n, Π_S ψ0+(u_k))).
  Ca `U13_OM_<S>`, S ∈ {dg0, cg1nmax, cg1nmean, cg1l2}, cùng args; e_S^om so DG0^om; phán quyết bền/lẫn/đổ áp CÙNG quy tắc
  cho họ stag-omega (thay cho monolithic). Monolithic vẫn báo kèm (e so DG0^mo, nêu rõ đỉnh DG0^mo do bước cứu).
  Run 48876070983 (kèm hồi quy byte của nhánh có cờ mới).
