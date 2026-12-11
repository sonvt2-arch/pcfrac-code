# Vòng 12-O — Phát hiện 2 với chuyển vị bậc hai (Q2), d vẫn Q1 (ghi trước, 10/12/2026)

Mở bởi 12-K (`ket-qua/2026-12-10-vong12-K/DIEM-YEU-MOI.md`, N5). Câu hỏi: cực đại nút (cg1nmax) hụt tải đỉnh so với
DG0 (Q1, khe hình học: nx200 −16,88 %, quad −3,23 %) — hụt đó còn không khi chuyển vị là Q2 trên tứ giác (cấu hình
phổ biến), d vẫn Q1? Không trùng 12-A…12-J (12-D làm tam giác P1).

## Mã (nhánh `vong12-O-udeg`, chỉ thêm)
`code/benchmark_A.py --udeg {1,2}` (mặc định 1 = đường cũ, không đổi lệnh nào).
- `--udeg 2`: V_u = Lagrange bậc 2 vectơ (Q2 trên tứ giác); V_d = Q1 như cũ.
- Khe hình học: bậc tự do giữa cạnh do DOLFINx suy từ tô-pô; cạnh mặt dưới khe nối đỉnh gốc, cạnh mặt trên nối đỉnh
  bản sao (khác đỉnh) nên nút giữa cạnh trên khe TỰ nhân đôi; nút đầu khe (0,5; 0,5) dùng chung như Q1. Kiểm bằng số:
  log in số nút V_u, phải bằng (2nx+1)² + nx (= 161 001 ở nx200: (nx+1)² đỉnh + nx/2 bản sao đỉnh + phần giữa cạnh
  + nx/2 bản sao giữa cạnh).
- Phản lực: công ảo với v = 1 trên MỌI bậc tự do của cạnh trên (locate_dofs_topological theo cạnh — gồm nút giữa
  cạnh Q2), 0 ở chỗ khác; đúng cho mọi bậc. Kiểm: bước 1 (đàn hồi) F(Q2) phải ≤ F(Q1) (không gian giàu hơn, cùng điều
  kiện chuyển vị → năng lượng và phản lực không tăng) và |F(Q2)/F(Q1) − 1| < 5 %.
- Sơ đồ H giữ định nghĩa:
  - dg0: ψ0+ tại tâm phần tử (DG0).
  - quad: H và ψ0+ tại điểm cầu phương; với u bậc 2 dùng bậc cầu phương 4 (Gauss 3×3 trên tứ giác; Q1 dùng bậc 2,
    Gauss 2×2) — ε của Q2 bậc 2 theo mỗi hướng, ψ0+ ~ ε² bậc 4. Số hạng g(d)H tích phân đúng bằng cùng quy tắc 3×3
    (nhất quán H ↔ số hạng).
  - cg1nmax: ψ0+ của từng phần tử tại 4 nút Q1 (đỉnh) của nó, max qua phần tử kề, H = max từng nút (V_d) — như cũ.
- Hồi quy: `.github/workflows/hoi-quy-udeg.yml` — mã main 5094250 vs mới, 1 nhân, nx200 khe hình học 40 bước,
  dg0 / cg1nmax / quad, so từng byte loaddisp + H-INVARIANT; thử khói `--udeg 2` dg0/cg1nmax/quad 5 bước 1 nhân và
  dg0 2 nhân (F bước 5 phải trùng 1 nhân tới sai số làm tròn). Chỉ gộp vào main và chạy ca chính khi cả ba TRÙNG
  TỪNG BYTE, thử khói EXIT=0, số nút V_u đúng và kiểm phản lực đạt.

## Ca (ghi trước; chi phí)
Chốt nx200 (không nx100): Q2 nx200 có ~322 000 bậc tự do u (≈ 4× Q1 nx200, chạy 2 h/ca Q1) — ước 8–15 h/ca, vừa
8 chặng × 320 phút của `chay-noi-11D.yml`; nx100 đổi h/ℓ của d (1,0 thay 0,5) nên không so được với số Q1 đã có.
`.github/chay-noi-vong12-O.json`, log vào `ket-qua/2026-11-24-vong11-D` (như 11-F/G/12-G), 1 nhân, args như
KB_*_geo_n1 (`ket-qua/2026-11-17-vong11-A`) + `--udeg 2`:
KO_dg0_u2_n1, KO_quad_u2_n1, KO_cg1nmax_u2_n1.

## Đo (không đổi sau khi thấy số)
- F_max (và F_init δ 0,10 báo kèm): `code/tai_khoi_nut.py`; θ 6ℓ: `code/measure_kink.py --ell 0.01 --dmin 0.2 --x0 0.60 --ve`.
- e_X = F_max(X, Q2) / F_max(dg0, Q2) − 1 (cùng udeg), X ∈ {cg1nmax, quad}; so cạnh e Q1: cg1nmax −16,88 %, quad −3,23 %.
- Báo kèm (không vào phán quyết): F_max(dg0, Q2)/768,10 − 1 (dịch tham chiếu theo bậc u); θ của ba ca.
- Phán quyết (theo e_cg1nmax):
  - e_cg1nmax < −5 % → "Phát hiện 2 còn ở Q2".
  - |e_cg1nmax| < 2 % → "Phát hiện 2 mất ở Q2".
  - còn lại → "lẫn".
- Ca không xong (chưa qua đỉnh): kích hoạt lại; vẫn không xong thì báo, không phán quyết. Không viết vào bản thảo.

## Bổ sung (11/12/2026, trước khi có số đỉnh — không đổi câu hỏi/đo/phán quyết)
Chặng 2 của run 48616137597 hỏng: ảnh `dolfinx/dolfinx:stable` lên v0.12.0 (mất `mesh.create_cell_partitioner`,
`--notch geom` lỗi). Huỷ run; điểm kiểm sau chặng 1 (dg0 bước 618, quad 548, cg1nmax 383; chạy trên v0.11) chép vào
`ket-qua/diem-kiem/`; chạy tiếp bằng `.github/workflows/chay-noi-12O.yml` (chép chay-noi-12G.yml: ghim
`dolfinx/dolfinx:v0.11.0`, chỉ đổi ds mặc định), cùng `.github/chay-noi-vong12-O.json`.
