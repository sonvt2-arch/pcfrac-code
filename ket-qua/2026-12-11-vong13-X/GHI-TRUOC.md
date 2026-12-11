# Vòng 13-X — tấm chữ L của Winkler: bài toán thứ ba, nứt cong hỗn hợp (ghi trước, 11/12/2026)

Điểm yếu cần vá: bài chỉ có họ SENT (+ SENS ở 12-C) và không so với thí nghiệm.
Câu hỏi: trên một bài toán bê tông có thí nghiệm (nứt khởi từ góc lõm, không khía, đường cong), nơi lưu H
(dg0 / cg1 ghi đè / cg1nmax / cg1nmean) có tái hiện các phát hiện SENT không: cg1 lệch đường, cg1nmax hụt tải (Phát hiện 2)?

## Bài toán (nguồn, đã kiểm)
| mục | giá trị | nguồn |
|---|---|---|
| hình học | [0,500]² mm bỏ [250,500]×[0,250]; góc lõm (250,250) | Winkler 2001 (luận án, Innsbruck UP); Winkler, Hofstetter, Niederwanger 2004, Proc. IMechE L 218:75–86; hình 1 của Mang, Walloth, Wick, Wollner 2020 (arXiv 2003.09459) |
| biên | cạnh dưới y = 0 (0 ≤ x ≤ 250) ngàm u = 0; u_y tăng dần trên dải 30 mm mặt dưới cánh tay (y = 250, 470 ≤ x ≤ 500) | Mang 2020 §3.1 (dải 30 mm Γ_uy); Mesgarnejad, Bourdin, Khonsari 2015 |
| dày | 100 mm (F kN = F[N/mm]·100/1000) | MDPI Appl. Sci. 16(21):10798 (2026) §5.4; Cervera et al. 2017 |
| E, ν | 25 850 MPa, 0,18 | Winkler 2004 (qua MDPI 2026, Cervera 2017); Mang 2020 Bảng 1 (μ = 10,95, λ = 6,16 GPa ⇒ E = 25,85 GPa, ν = 0,18) |
| AT2: Gc | 0,089 N/mm | Mang 2020 Bảng 1 (8,9·10⁻⁵ kN/mm), giá trị chuẩn benchmark phase-field |
| WU: ft, Gf | 2,7 MPa; 0,065 N/mm | Winkler et al. 2004 (qua MDPI 2026: "E = 25.85 GPa, ν = 0.18, ft = 2.7 MPa, Gf = 65 N/m"). Nhất quán: l_ch = E·Gf/ft² = 230 mm, a1 = 4 l_ch/(πℓ) = 29,3 ≥ 3/2 ✓ (đây là bộ vật liệu thật, không phải bộ lai như 11-I) |
| ℓ | 10 mm | chọn (Mang 2020 dùng ε = 14 mm); ℓ/250 = 0,04 |
| khác | biến dạng phẳng, tách Amor, d = 0 cưỡng bức ở x ≥ 400 mm (chặn nứt giả ở mép dải tải, như Mang 2020 Nhận xét 1) | |

Dữ liệu thí nghiệm định lượng (đường tải–chuyển vị và dải đường nứt số hoá) **không truy cập được trong phiên** (chỉ có ở dạng hình trong Winkler 2001/2004 và các bài trích lại). Vì vậy:
- Tải: F_max báo bằng kN để đối chiếu sau; **không có phán quyết số so với thí nghiệm**. (AT2: F_max phụ thuộc ℓ, so tải tuyệt đối với thí nghiệm vốn không có nghĩa; WU dùng ft, Gf thật nên con số WU là con số đáng đối chiếu.)
- Đường: dùng **tiêu chí định tính ghi trước** rút từ mô tả thí nghiệm ("crack starts at the re-entrant corner and curves upward", MDPI 2026; "evolves diagonally upwards … consistent with experimental crack distribution", Shen, Arruda, Pagani 2022): DG0 "gần dải thí nghiệm" nếu (a) khởi ở góc: cột x = 240 có vết (max d ≥ 0,9) với y_c ∈ [240, 270]; (b) băng qua chân đứng: xmin (d ≥ 0,95) ≤ 30 mm; (c) đi lên vừa phải: y(x=30) − 250 ∈ [0, 125] mm. Đủ cả ba: "gần dải"; thiếu (c) hoặc (a): "ngoài dải"; vết không băng qua: "chưa đủ".

## Mã
`code/benchmark_L.py` mới (chép logic lưu H của benchmark_A.py: dg0 = nội suy tâm; cg1 = nội suy nút ghi đè; cg1nmax/cg1nmean = psi+ tại nút của từng phần tử rồi max/trung bình). Không sửa benchmark_A.py ⇒ không cần hồi quy. Chạy 1 nhân/ca.
Lưới Q1 đều có cấu trúc: h = 5 mm (h/ℓ = 0,5; 7 500 ô) và h = 2,5 mm (h/ℓ = 0,25; 30 000 ô).
Tải: u_y từ 0 tới 1,0 mm, 500 bước đều (Δu = 0,002 mm); vòng so le ≤ 200, dừng khi max|Δg| < 1e-6. Dừng ca khi vết (d ≥ 0,95) tới x ≤ 30 mm, hoặc F < 25 % đỉnh, hoặc hết u.

**Công khai**: trước khi ghi tệp này đã chạy thử khói cục bộ (DOLFINx 0,10) ở lưới h = 10 mm (h/ℓ = 1, KHÔNG thuộc thiết kế) để kiểm mã: AT2 dg0 F_max 14,83 kN, đường gần ngang y ≈ 245; AT2 cg1nmax 11,40 kN (−23 %), đường chéo 45° (Hd = 18ℓ); WU cg1nmean đỉnh ≈ 8,8 kN (dừng giữa chừng). Lưới thô h/ℓ = 1 bị thiên hướng lưới (đường chéo ô) — đây là lý do giữ h/ℓ ≤ 0,5; các số này không vào phán quyết.

## Ca (16) — workflow `.github/workflows/vong13-X.yml`, 4 job × 4 ca song song, log vào `ket-qua/2026-12-11-vong13-X/chay/`
Tag `X_<AT2|WU>_<dg0|cg1|cg1nmax|cg1nmean>_h<5|2.5>`. Đối số: `--model M --Gc (0.089|0.065) --h H --hspace S --ell 10 --umax 1.0 --steps 500 --maxstagg 200`.

## Đo (không đổi sau khi thấy số) — `code/do_L.py DIR X... DG0`
- Tải: F_max = max|F| trên loaddisp (kN). e = (F_X − F_DG0)/F_DG0 cùng mô hình, cùng lưới. |e| < 2 % khớp, > 5 % lệch, còn lại lẫn.
- Đường: đường tâm theo cột (x ∈ [30, 240], max d ≥ 0,9, trung bình trọng số d của nút d ≥ 0,9 trong ±2ℓ quanh argmax). Hd = Hausdorff rời rạc giữa đường tâm X và DG0 (cùng lưới): Hd < 1ℓ "không lệch đường", > 2ℓ "lệch đường", còn lại lẫn. Báo kèm y(125), y(30), góc khớp trên các cửa sổ x [200,240], [100,150], [30,70] và Δθ so DG0.
- Hai đường được so ở trạng thái cuối của mỗi ca (mỗi ca dừng theo luật dừng riêng); ca chưa băng qua thì Hd chỉ trên phần chung đã có.

## Phán quyết định trước (AT2 là chính; WU báo cùng luật, riêng)
- **P1 (DG0 với thí nghiệm)**: theo tiêu chí định tính (a)(b)(c) ở cả hai lưới.
- **P2 (cg1 lệch đường)**: xác nhận nếu Hd(cg1, DG0) > 2ℓ ở cả hai lưới; bác nếu < 1ℓ ở cả hai; còn lại lẫn.
- **P3 (cg1nmax hụt tải cùng dấu Phát hiện 2)**: xác nhận nếu e(cg1nmax) < −5 % ở cả hai lưới; bác nếu |e| < 2 % ở cả hai; còn lại lẫn. cg1nmean báo cùng ngưỡng.
- Xu thế h/ℓ 0,5 → 0,25 (|e| và Hd giảm = hội tụ về DG0) báo kèm.
Ca không xong (hết giờ trước đỉnh hoặc vỡ): báo, không vào phán quyết. Không viết vào bản thảo.

## Theo dõi
- Run 48764813192 (11/12): ảnh Actions là DOLFINx 0.12, `dolfinx.fem.set_bc` không còn → mọi ca vỡ ở dòng 0 (3 s, không có số). Sửa: dựng trường ảo phản lực bằng `DirichletBC.set` (kết quả trùng từng ký tự với bản cũ trên thử khói 0.10). Huỷ run đó (của phiên này), xoá log vỡ, chạy lại. Thiết kế không đổi.

## Bổ sung 13-X2 (ghi trước, 11/12/2026, sau KET-QUA 43e9400, theo yêu cầu phiên mẹ: vá P1)
**Số thí nghiệm nêu bằng văn bản (đã tìm, không số hoá hình):**
- Zhang P., Tang K., "A Deep Energy Method for Elasto-Plastic Phase-Field Fracture in Quasi-Brittle Solids", bản thảo SSRN 7162513 (đăng 22/07/2026), doi 10.2139/ssrn.7162513. Câu (trích đoạn tìm kiếm, mục L-panel): "…with a slight upward curvature; **the experimental peak load band is 7–8 kN** [39, 58]", trong đó [58] = Winkler. Đây là nguồn thứ cấp, bản thảo chưa bình duyệt và là nguồn văn bản duy nhất tìm được. Toàn văn PDF không tải được (SSRN chặn), nên chưa kiểm được [39].
- Không nguồn nào khác đã đọc nêu số: Mang 2020, Cervera 2017, Bharali 2022 (arXiv 2202.10040) chỉ có "experimental range (shaded region)"; MDPI 2026 và Shen 2022 chỉ mô tả "crack starts at the re-entrant corner and curves upward" / "evolves diagonally upwards".
- Dải đường nứt: **không có số trong văn bản** ⇒ đường được phán theo kiểu "so định tính đường nứt", dùng tiêu chí (a)(b)(c) đã ghi trước ở trên.

**Ca chạy lại** (`.github/workflows/vong13-X2.yml`, tag `X2_<WU|AT2>_dg0_h5`): DG0, h/ℓ = 0,5, đối số y hệt 13-X, chỉ nới luật dừng: `--fstop 0.05` (dừng khi F < 5 % đỉnh; cờ mới, mặc định 0,25 giữ nguyên hành vi cũ), vẫn dừng khi vết (d ≥ 0,95) tới x ≤ 30 mm, hoặc hết u = 1,0 mm.

**P1 (thay luật cũ, không đổi sau khi thấy số):**
- Tải: chỉ WU (vật liệu Winkler thật) được phán. F_max DG0 ∈ [7, 8] kN: "trong dải"; ngoài dải nhưng trong [6,3; 8,8] kN (±10 % mép dải): "gần dải"; còn lại "ngoài dải". AT2 chỉ báo kèm (F_max phụ thuộc ℓ). **Công khai**: F_max WU dg0 ở h5/h2.5 (8,32 / 8,15 kN) đã biết từ 13-X. Đỉnh không đổi khi nới luật dừng (đường tải trùng tới đỉnh), nên phán quyết tải là hậu nghiệm với số đã thấy; chỉ phần đường là mới.
- Đường (so định tính): DG0 X2 đạt (a) khởi ở góc, (b) băng qua chân đứng tới x ≤ 30 mm, (c) y(x=30) − 250 ∈ [0, 125] mm: "phù hợp định tính với mô tả thí nghiệm". Thiếu (b) vì hết u: "chưa đủ". Thiếu (a) hoặc (c): "không phù hợp".
