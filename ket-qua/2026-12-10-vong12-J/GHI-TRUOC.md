# Vòng 12-J — mô hình AT1: độ nhạy F_max theo nơi lưu H (ghi trước, 10/12/2026)

Câu hỏi: với AT2, nơi lưu H làm lệch tải đỉnh khe hình học kéo (cực đại nút −16,88/−13,76 %, trung bình nút −7,03/−5,33 %
so với DG0 768,10/733,41 N/mm ở nx200/400). AT1 có ngưỡng đàn hồi (d = 0 khi H < H_c = 3Gc/(16ℓ)): độ nhạy đó còn không?

## Mã (quy tắc chỉ-thêm)
`code/benchmark_A.py --model AT1`: w(d) = d, c_w = 8/3, g(d) = (1−d)² + 1e−7 (như AT2), ràng buộc d_old ≤ d ≤ 1 bằng
vinewtonrsls (đường `_SNES_STYLE` sẵn có; thiếu thì dừng). Thêm nhánh `elif` cho hàm suy biến, `_g_num`, H_crit (in σ_c);
đường AT2/WU không đổi lệnh nào. Nhánh `vong12-J-at1`.
Hồi quy `.github/workflows/hoi-quy-at1.yml`: mã cũ (main trước khi gộp) vs mới, 1 nhân, nx200 khe hình học 40 bước,
AT2 dg0, AT2 cg1nmax, WU dg0 — so từng byte loaddisp và H-INVARIANT; thử khói AT1 5 bước dg0/cg1nmax/cg1nmean (2 nhân).
Chỉ gộp main khi cả ba TRÙNG TỪNG BYTE và thử khói EXIT=0.

## Thử ngưỡng σ_c (ghi trước)
`code/thu_at1_nguong.py`: thanh kéo một trục đồng nhất, E = 210000, Gc = 2,7, ℓ = 0,01 → σ_c = √(3EGc/(8ℓ)) = 4611,1 MPa;
ε tăng đều 600 bước tới 1,5 ε_c, cùng phiếm hàm/bộ giải với nhánh AT1. Khớp nếu |σ_peak/σ_c − 1| < 2 %, max d dưới ngưỡng < 1e−6
và max|d − (1 − H_c/H)₊| < 1e−3; |e| > 5 % lệch; còn lại lẫn. Không khớp → không chạy ca chính, sửa mã.

## Ca (ghi trước)
`.github/chay-noi-vong12-J.json`, workflow `chay-noi-11D.yml` (log vào `ket-qua/2026-11-24-vong11-D`, artifact `ck11d-J12_*`):
args như KB_*_geo (AT2) đổi `--model AT1`:
- nx200, 1 nhân: J12_AT1_dg0_geo_n1, J12_AT1_cg1nmax_geo_n1, J12_AT1_cg1nmean_geo_n1
- nx400, 4 nhân (11-H: n1 = n4): J12_AT1_dg0_geo_nx400_n4, J12_AT1_cg1nmax_geo_nx400_n4, J12_AT1_cg1nmean_geo_nx400_n4
Chuỗi cạn chưa qua đỉnh → tải artifact cuối vào `ket-qua/diem-kiem`, kích hoạt lại cùng `ds`.

## Đo (không đổi sau khi thấy số)
- F_max (và F_init δ 0,10 báo kèm): `code/tai_khoi_nut.py`; θ 6ℓ: `code/measure_kink.py --ell 0.01 --dmin 0.2 --x0 0.60 --ve` (báo kèm).
- e_X = (F_max,X − F_max,DG0-AT1)/F_max,DG0-AT1 cùng lưới, X ∈ {cg1nmax, cg1nmean}: |e| < 2 % khớp, > 5 % lệch, còn lại lẫn.
- Phán quyết (theo cg1nmax, sơ đồ lệch mạnh nhất ở AT2):
  - lệch ở cả hai lưới → "độ nhạy theo nơi lưu H tồn tại ở AT1";
  - khớp ở cả hai lưới → "ngưỡng đàn hồi AT1 xoá độ nhạy";
  - còn lại → "lẫn". cg1nmean phân loại báo kèm cùng quy tắc.
- Báo kèm (không vào phán quyết): tỉ số e_AT1/e_AT2 cùng sơ đồ cùng lưới; F_max DG0 AT1 vs AT2.
- Ca không xong: báo, không vào phán quyết. Không viết vào bài báo.

## Theo dõi
- 10/12 18h17: hồi quy run 48601810194 (`hoi-quy/ket-luan.txt`): AT2 dg0, AT2 cg1nmax, WU dg0 TRÙNG TỪNG BYTE; thử ngưỡng
  σ_peak = 4611,1283 vs σ_c = 4611,1278 MPa (e = +0,0000 %), d dưới ngưỡng = 0, max|d − giải tích| = 3e−13 → KHỚP; khói AT1 ×3 EXIT=0.
  Gộp main (f615b32, cherry-pick 307838b). Trong lúc chờ, main đã nhận thêm --refine-tip/--stagtol (session khác); phần AT1 chỉ là
  nhánh `elif args.model == "AT1"` + lựa chọn mới, không chạm dòng nào của các thay đổi đó, nên đường AT2/WU vẫn không đổi lệnh nào.
  Ca chính: chay-noi-11D run 48614483071, ds = `.github/chay-noi-vong12-J.json`.
