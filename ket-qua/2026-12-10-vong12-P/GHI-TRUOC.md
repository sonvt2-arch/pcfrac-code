# Vòng 12-P — phép tách Amor nhất quan 3D biến dạng phẳng (điểm yếu N9), ghi trước 10/12/2026

## Câu hỏi
Mã 2D dùng Amor với K = λ+μ và phần lệch 2D (`--split amor`); chạy hex dùng Amor 3D. Phép tách nhất quán với biến dạng phẳng
(ε_zz = 0, K = λ+2μ/3, lệch 3D: |dev ε|² = |ε|² − tr²ε/3) là `--split amor3d` (cờ mới). Độ hụt tải đỉnh của cực đại nút (cg1nmax)
và trung bình nút (cg1nmean) so với DG0, và thứ hạng sơ đồ, có giữ khi đổi sang amor3d không?
Ghi chú lý thuyết: khi tr ε > 0 cả hai cho ψ+ = năng lượng toàn phần; chỉ khác ở vùng nén (amor3d: ψ+ = μ(|ε|² − tr²/3),
amor: μ(|ε|² − tr²/2)).

## Mã
`code/benchmark_A.py`: thêm "amor3d" vào choices của `--split` và một nhánh `if args.split == "amor3d"` trước nhánh amor; không đổi lệnh nào khác.
Nhánh `claude/split-amor3d`. Hồi quy `.github/workflows/hoi-quy-amor3d.yml`: mã cũ (ac6833a3195f56cfb29705f0a9d68ff540d5d563) vs mới, 40 bước nx200 khe hình học,
- 10/12 18h45: lần hồi quy 1 (run 48607124231) trùng từng byte nhưng gốc ac6833a đã cũ (main có thêm AT1, udeg…); dựng lại nhánh trên main 3604f95e6cc22b0dd26836e175073a2b8f13212f, chạy lại hồi quy với gốc đó trước khi gộp.
dg0 và cg1nmax, so từng byte loaddisp và H-INVARIANT; thử khói amor3d 5 bước. Gộp vào main CHỈ khi trùng từng byte và khói EXIT=0.
(Dòng in "BIEN THE CHAN DOAN" vẫn in cho amor3d vì không đổi lệnh in cũ — bỏ qua.)

## Ca (sau khi gộp), `.github/chay-noi-vong12-P.json`, workflow `chay-noi-11D.yml`, tag tiền tố KP_
Args như KB_*_geo (vòng 11-A) với `--split amor3d`:
- KP_dg0_n1, KP_cg1nmax_n1, KP_cg1nmean_n1: nx200, 1 nhân.
- KP_dg0_nx400_n4, KP_cg1nmax_nx400_n4, KP_cg1nmean_nx400_n4: nx400, 4 nhân (11-H: n1 = n4).
Tham chiếu amor (11-A): DG0 768,10 / 733,41 N/mm; e_cg1nmax −16,88 / −13,76 %; e_cg1nmean −7,03 / −5,33 % (nx200 / nx400).

## Đo (không đổi sau khi thấy số)
- F_max: `code/tai_khoi_nut.py`; θ 6ℓ: `code/measure_kink.py --ell 0.01 --dmin 0.2 --x0 0.60 --ve` (báo kèm).
- e_s = (F_s − F_DG0)/F_DG0, cùng phép tách, cùng lưới. Δe_s = e_s(amor3d) − e_s(amor), đơn vị điểm %.
- Mỗi (sơ đồ, lưới): |Δe| < 1 điểm % = bền; > 3 điểm % = không bền; còn lại lẫn.
- Thứ hạng: thứ tự F_max của DG0 > cg1nmean > cg1nmax ở mỗi lưới.
- Phán quyết chung: "bền" nếu cả 4 |Δe| < 1 và thứ hạng giữ ở cả hai lưới; "không bền" nếu có |Δe| > 3 hoặc thứ hạng đảo; còn lại "lẫn".
- Báo kèm F_max DG0 hai phép tách và (F_amor3d − F_amor)/F_amor. Ca không xong: báo, không vào phán quyết. Không viết vào bản thảo.
- 10/12 19h45: hồi quy lần 2 (run 48619466588, gốc 3604f95) trùng từng byte dg0, cg1nmax; khói EXIT=0. Main đã thêm 12-L (c52d5b3, chỉ điều kiện chặn --jitter); áp đúng 2 hunk amor3d lên main mới — tệp gộp = nhánh đã hồi quy + đúng thay đổi 12-L (kiểm bằng diff). Gộp và kích hoạt chạy.
- 11/12 22h: run 48631757347 chặng 2 chạy trên dolfinx:stable mới (0.12, digest 2f63…) → mpirun -n 4 lỗi alloc, không thêm bước; chặng 1 (cả 6 ca) chạy digest 2ae4… (0.11; nx400 n4 chạy được). Huỷ run; đưa điểm kiểm nx400 (bước 558/472/526) vào ket-qua/diem-kiem; chạy tiếp `.github/chay-noi-vong12-P-400.json` trên main đã ghim v0.11.0. nx200 giữ kết quả chặng 1.
