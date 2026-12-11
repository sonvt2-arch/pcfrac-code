# Vòng 12-B — hiệu ứng cực đại nút có cần điểm kỳ dị không? Khía tròn (ghi trước, 10/12/2026)

Câu hỏi: ở khe hình học (mũi nhọn, ψ0+ kỳ dị), cực đại nút (cg1nmax) cho tải đỉnh thấp hơn DG0
(nx200 −16,88 %, nx400 −13,76 %); 11-G cho thấy bỏ các nút trong 2h quanh đầu khe thì khớp DG0. Nếu thay khe
bằng khía KHÔNG kỳ dị (đáy tròn bán kính ρ, ứng suất hữu hạn, được lưới phân giải), cực đại nút có còn lệch DG0?

## Mã
`code/benchmark_A.py --notch round --rho ρ` (nhánh `claude/vong12-B-khia-tron`, chỉ THÊM lựa chọn/nhánh):
khía chữ U, miền khoét N = {x < 0,5 − ρ, |y − 0,5| < ρ} ∪ đĩa tâm (0,5 − ρ; 0,5) bán kính ρ, đáy khía tại
(0,5; 0,5) như mũi khe hình học. Cùng lưới Q1 nx × nx; bỏ ô có nút nằm hẳn trong N, lặp bỏ thêm ô có ≥ 3 nút
trên biên khía; nút biên khía chiếu lên ∂N (mặt thẳng y = 0,5 ± ρ, cung tròn chiếu theo bán kính). ρ là bội của h.
Không đặt d = 1. Kiểm cục bộ (numpy): định thức góc nhỏ nhất / h² = 0,93 / 0,99 (ρ 2ℓ, nx200/400), 0,995 / 0,999 (5ℓ).

Hồi quy: `.github/workflows/hoi-quy-round.yml` — mã cũ (0261b8b) vs mới, 40 bước nx200, khe hình học dg0 /
cg1nmax / cg1nmean + hàng-nút dg0, so từng byte loaddisp và H-INVARIANT; thử khói `--notch round --rho 0.02`
5 bước (dg0, cg1nmax, cg1nmean 1 nhân; cg1nmax 2 nhân). Kết quả `hoi-quy/ket-luan.txt`. Chỉ gộp vào main và chạy ca
chính khi cả bốn TRÙNG TỪNG BYTE và thử khói EXIT = 0.

## Ca (ghi trước)
`.github/chay-noi-vong12-B.json`, workflow `chay-noi-11D.yml` (log vào `ket-qua/2026-11-24-vong11-D`, như 11-F/G),
tham số như KB_*_geo (AT2, ℓ = 0,01, amor, clamp, E 210000, ν 0,3, Gc 2,7, 800 bước, umax 0,008):
ρ ∈ {0,02 (2ℓ), 0,05 (5ℓ)} × nx ∈ {200 (1 nhân), 400 (4 nhân; 11-H: n1 = n4)} × H ∈ {dg0, cg1nmax, cg1nmean}
= 12 ca, tag `KRB_<H>_r<2|5>_nx<nx>_n<nhân>`. Chuỗi cạn chưa qua đỉnh → tải artifact ck11d-<tag> vào
ket-qua/diem-kiem, kích hoạt lại.

## Đo (không đổi sau khi thấy số)
- F_init (δ 0,10) và F_max: `code/tai_khoi_nut.py`; θ 6ℓ: `code/measure_kink.py --ell 0.01 --dmin 0.2 --x0 0.60 --ve`.
- e = (F_max(H) − F_max(DG0))/F_max(DG0), CÙNG ρ và cùng lưới, H ∈ {cg1nmax, cg1nmean}.
- Phán quyết mỗi (ρ, nx) cho cg1nmax: |e| < 2 % khớp; |e| > 5 % lệch; còn lại lẫn.
- Kết luận chung dùng ρ = 2ℓ (khía tròn gần khe nhất), hai lưới:
  - cả hai khớp → "hiệu ứng do điểm kỳ dị";
  - cả hai lệch → "không chỉ do kỳ dị";
  - khác → "lẫn".
  ρ = 5ℓ, cg1nmean, F_init, θ và so DG0 khía tròn với DG0 khe (701,32 / 768,10 / 733,41) báo kèm, không vào phán quyết
  (ρ = 5ℓ trái phán quyết thì ghi rõ, không đổi phán quyết). Ca không xong: báo, không vào phán quyết.
  Không viết vào bản thảo.

## Bổ sung trước khi có kết quả ca chính (10/12, 18:25 UTC)
Hồi quy lần 1 (run 48602112955, cũ 0261b8b vs nhánh): ĐẠT (4 trùng từng byte, khói 1 và 2 nhân EXIT = 0).
Khi gộp, main đã đổi benchmark_A.py (f615b32: AT1, --refine-tip, --stagtol); lần gộp đầu (b5584a3) ghi đè nhầm
các thay đổi đó, đã khôi phục sau ~20 s (3b5ae50 = f615b32 + chỉ nhánh round; run Actions 48614878587 trên b5584a3
đã hủy). Hồi quy lần 2: cũ f615b32 vs main 3b5ae50, cùng phép so → `hoi-quy-2/ket-luan.txt`; ca chính chỉ chạy khi đạt.

## Bổ sung 2 (10/12, 19:55 UTC, trước khi có kết quả ca chính)
Hồi quy lần 2 (run 48615035448): bốn đường cũ TRÙNG TỪNG BYTE, nhưng khói in "NOTCH DOFS = 1 sharp=True": khi gộp,
khối `if args.notch == "round"` của notch() bị patch chèn lệch vào docstring psi_pos (vô hại cho đường cũ, nhưng nhánh
round đặt d = 1 ở nút đáy khía). Đã chuyển khối về notch(). Hồi quy lần 3: cũ acc4473 (main trước sửa) vs main sau sửa,
cùng phép so + khói (phải in "NOTCH DOFS = 0 --notch round") → `hoi-quy-3/ket-luan.txt`. Ca chính kích hoạt song song;
CHỈ dùng khi hồi quy lần 3 đạt và log ca chính in "NOTCH DOFS (nhan 0, cuc bo) = 0   --notch round".

## Bổ sung 3 (11/12, 11:00 UTC)
Ba ca nx400 4 nhân ρ = 5ℓ dừng ở bước ~220 (u ≈ 2,2e-3, giai đoạn đàn hồi) vì quá 20 lần giải hư hỏng SNES = −5
(`--maxbad` mặc định 20) — không có đỉnh, không dùng. Chạy lại cùng args + `--maxbad 100000` (như 47 ca trước đây),
tag thêm hậu tố `_mb` (`.github/chay-noi-vong12-B-mb.json`). Ca nx400 ρ = 2ℓ đang chạy: nếu cũng dừng vì maxbad thì chạy lại
cùng cách. Phép đo và phán quyết không đổi.

## Bổ sung 4 (11/12, 22:05 UTC)
Ảnh dolfinx/dolfinx:stable lên 0.12 ngày 11/12; main ebf0d9c ghim v0.11.0. Mọi chặng 1 của run 48633195760 chạy trên
digest sha256:2ae4bfbc0d90 — trùng digest của hồi quy lần 3 (10/12, 0.11) → kết quả nx200 hợp lệ. Đã hủy chặng 2 (queued, sẽ
dùng :stable) và run _mb 48768357033 (chưa chạy). Điểm kiểm chặng 1 của 3 ca nx400 ρ = 2ℓ (artifact ck11d-*) chép vào
ket-qua/diem-kiem; kích hoạt lại 3 ca đó (chạy tiếp, args không đổi) + 3 ca ρ = 5ℓ _mb bằng `.github/chay-noi-vong12-B-tiep.json`
trên main đã ghim v0.11.0.
