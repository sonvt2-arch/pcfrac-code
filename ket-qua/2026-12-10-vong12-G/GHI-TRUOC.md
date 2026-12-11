# Vòng 12-G — nghiệm chuẩn "surfing": G = Gc hiệu dụng? (ghi trước, 10/12/2026)

Câu hỏi: ở trạng thái lan dừng của bài toán surfing (Hossain, Hsueh, Bourdin, Bhattacharya, JMPS 2014),
năng lượng giải phóng G đo bằng tích phân J có bằng độ dai hiệu dụng rời rạc của AT2 không, với từng
cách lưu H (dg0, cg1nmax, cg1nmean, quad)? Đây là phép thử có nghiệm biết trước, độc lập với tải đỉnh SENT.

## Gc hiệu dụng (kiểm tài liệu)
AT2 rời rạc: Gc_eff = Gc (1 + h/(2ℓ)) — Bourdin, Francfort, Marigo (2000/2008); nhắc lại và suy dẫn
(bão hoà d = 1 trên một phần tử, Γ_sl = Γ + h/(c_w ℓ), c_w = 2 với AT2) trong Castillón, Segurado, Romero,
arXiv:2605.03731, mục 4.2 và phụ lục A (phương trình 35, A.3). Dạng tổng quát 1 + h/(c_w ℓ); AT1 là
1 + 3h/(8ℓ). Với ℓ = 0,01, h = 1/nx: nx200 → Gc_eff = 1,25 Gc; nx400 → 1,125 Gc.

## Mã (nhánh `vong12-G-surfing`, chỉ thêm)
`code/benchmark_A.py --load surfing` (+ `--surf-g`, `--surf-da`, `--surf-nr`), chỉ với `--notch geom`:
- Biên ngoài [0,1]² toàn bộ Dirichlet u = trường chuyển vị đầu khe Mode I LEFM (biến dạng phẳng,
  κ = 3 − 4ν, E' = E/(1 − ν²)) tâm (x_c, 0,5); mặt khe hình học tự do. θ đo từ y_c = 0,5 + ε/2 để mặt
  dưới khe θ = −π, bản sao mặt trên θ = +π.
- K tăng tuyến tính 0 → K_ap trong nr = 10 bước tại x_c = 0,5, rồi x_c tăng Δ = ℓ/4 = 0,0025 mm/bước.
  K_ap² / E' = Gc_eff dự đoán (= Gc(1 + h/(2ℓ))), để sơ đồ đúng thì mũi nứt bám tâm trường.
- G đo bằng tích phân J dạng miền: J = ∫ g(d)[σ0_ij u_i,1 q_,j − ψ0 q_,1] dx (năng lượng đàn hồi thật
  của bài toán chuyển vị, σ = g(d)σ0), q = 1 khi r < r1, tuyến tính về 0 tại r2, r tính từ mũi nứt x_t
  (nút xa nhất trên hàng y = 0,5 có d > 0,5). Vành chính (r1, r2) = (0,05; 0,10); vành phụ (0,03; 0,06)
  để kiểm độc lập đường. In mỗi bước dòng `SURF` (x_c, x_t, J/Gc, J2/Gc, J/Gc_eff, Gs = Gc·Γ(d)); cột F
  của loaddisp = J, cột u = x_c.
- Đường cũ không đổi lệnh nào. Hồi quy `.github/workflows/hoi-quy-surfing.yml`: mã cũ (1980d25) vs mới,
  40 bước SENT nx200 khe hình học, dg0 / cg1nmax / quad, so từng byte loaddisp + H-INVARIANT; thử khói
  surfing 15 bước 1 và 2 nhân (phải in cùng J tới sai số làm tròn). Kiểm đúng của J: bước 1 (K = K_ap/10,
  vết nứt chưa lan) phải cho J/(K²/E') trong 2 % của 1, tức J/Gc ≈ 0,0125 ở nx200. Chỉ chạy ca chính và
  gộp vào main khi cả ba TRÙNG TỪNG BYTE, thử khói EXIT=0 và kiểm J đạt.

## Ca (ghi trước)
`.github/chay-noi-vong12-G.json`, workflow `chay-noi-11D.yml` (log vào `ket-qua/2026-11-24-vong11-D`, như
11-F/G): AT2, ℓ = 0,01, amor, E = 210000, ν = 0,3, Gc = 2,7, 80 bước (x_c cuối = 0,675):
KS12_{dg0,cg1nmax,cg1nmean,quad}_nx200_n1 và KS12_{…}_nx400_n4.

## Đo và phán quyết (không đổi sau khi thấy số)
- Cửa sổ dừng: bước 61–80 (x_c ∈ [0,6275; 0,675], sau ≥ 11ℓ dịch chuyển). Ĵ = trung bình J (vành chính).
- e = Ĵ / Gc_eff − 1, Gc_eff = Gc(1 + h/(2ℓ)).
- Điều kiện hợp lệ: (a) dừng: |độ dốc hồi quy tuyến tính J theo bước × 19| / Ĵ ≤ 2 %; (b) mũi nứt lan:
  x_t(80) − x_t(60) ≥ 0,03 mm. Không đạt → ca "không dừng", báo e nhưng không phán quyết.
- Phán quyết từng sơ đồ × lưới: |e| < 2 % → ĐÚNG (G = Gc_eff); |e| > 5 % → SAI; còn lại → LẪN.
  Kết luận mỗi sơ đồ: hai lưới cùng phán quyết thì lấy, khác nhau → "lẫn (phụ thuộc lưới)".
- Báo kèm, không vào phán quyết: Ĵ/Gc (thô), Ĵ2/Ĵ (độc lập đường), độ dốc dGs/dx_t trong cửa sổ chia
  Gc_eff (tốc độ năng lượng mặt), độ trễ x_c − x_t, θ (measure_kink 6ℓ nếu workflow chạy), xếp hạng
  sơ đồ so với thứ tự F_max SENT (DG0 > cg1nmean > cg1nmax).
- Ca không xong: báo, không phán quyết. Không viết vào bản thảo.

## Bổ sung trước khi có kết quả (10/12, 18:15 UTC)
Hồi quy lần 1 (run 48602245707, cũ 1980d25 vs nhánh e0864c1): dg0 / cg1nmax / quad TRÙNG TỪNG BYTE;
thử khói surfing EXIT=0, 1 nhân = 2 nhân từng chữ số; bước 1: J/Gc = 0,012546 so với K²/E' = 0,0125
(lệch 0,37 % < 2 %) → kiểm J đạt (`hoi-quy/ket-luan.txt`). Trong lúc đó main đã nhận cờ của 12-A
(--refine-tip) và 12-I (--stagtol), nên bản vá được áp lại lên main cc3d32e (nhánh `vong12-G-surfing2`)
và hồi quy lại cũ cc3d32e vs mới (`hoi-quy-2/`); chỉ gộp và chạy ca chính khi lần 2 cũng đạt mọi điều kiện.
Hồi quy lần 2 (run 48612936783, cũ cc3d32e) và lần 3 (run 48623243290, cũ 93447eb): cả ba TRÙNG TỪNG BYTE,
thử khói 1 = 2 nhân, J bước 1 như lần 1. Main tiếp tục nhận cờ của các vòng khác (12-L, 12-P, 12-B — các
vùng mã rời nhau, bản vá áp sạch), nên gộp bản vá lên main 643ce5661ada0f2114052d599014d99baf3939ce (19:55 UTC) và chạy ngay hồi quy lần 4
SAU gộp (cũ 643ce5661ada0f2114052d599014d99baf3939ce vs main đã gộp, `hoi-quy-4/`); không trùng từng byte → hoàn tác gộp ngay và bỏ ca chính.
Hồi quy lần 4 SAU gộp (run 48633609861): cả ba TRÙNG TỪNG BYTE, thử khói EXIT=0, J bước 1 khớp → giữ gộp; ca chính run 48633615372.

## Bổ sung vận hành (11/12, 17:40 UTC; trước khi phân tích bất kỳ ca nào)
Run 48633615372: cg1nmax_nx200 và cg1nmean_nx200 xong 80 bước; dg0_nx200 và quad_nx200 lỗi ngay khi dựng lưới
vì ảnh `dolfinx/dolfinx:stable` đổi sang v0.12.0 lúc 13:04 UTC (mất `mesh.create_cell_partitioner`); 4 ca nx400
hết giờ chặng 1. Đã hủy run (chặng 2 sẽ gặp cùng lỗi), đưa điểm kiểm 4 ca nx400 vào `ket-qua/diem-kiem/`, chạy
tiếp bằng `.github/workflows/chay-noi-12G.yml` = bản chép chay-noi-11D.yml chỉ ghim container v0.11.0 (cùng phiên
bản đã chạy mọi ca trước), danh sách `.github/chay-noi-vong12-G2.json` (6 ca còn lại). Không đổi mã, ca, đo, phán quyết.
