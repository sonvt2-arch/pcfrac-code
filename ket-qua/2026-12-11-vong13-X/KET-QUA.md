# Vòng 13-X — tấm chữ L của Winkler: kết quả (11/12/2026)

Ghi trước: `GHI-TRUOC.md` (commit 8454709, push trước khi có số). Run Actions 48793684057 (DOLFINx 0.12, 1 nhân/ca, 4 ca song song/job).
Đo: `python3 code/do_L.py ket-qua/2026-12-11-vong13-X/chay X_<M>_{cg1,cg1nmax,cg1nmean,dg0}_h<H>` (DG0 là tag cuối). Log, loaddisp, duong_*.npz trong `chay/`.

## Trạng thái ca
- 12/16 ca (AT2 h5, WU h5, WU h2.5) xong, đều dừng theo luật "F < 25 % đỉnh".
- 4 ca AT2 h2.5 **hết giờ** (330 phút, EXIT 124) sau bước 121–140, **đã qua đỉnh** (F cuối 39–58 % đỉnh). Theo luật ghi trước, F_max dùng được. Đường lấy từ tệp lưu tạm (bước 120/130/140), vết mới tới x ≈ 170–205 mm, nên Hd ở lưới này chỉ đo trên đoạn ngắn đầu vết.
- Không ca nào có vết băng qua chân đứng: luật dừng F < 25 % kích hoạt khi vết DG0 mới tới x ≈ 120 mm. Đây là sai sót thiết kế của tôi, vì luật dừng lấy từ SENT mà tôi không kiểm cho tấm L. Hệ quả: tiêu chí (b) không bao giờ đạt.

## Số chính (F kN, dày 100 mm; e so DG0 cùng mô hình, cùng lưới; Hd = Hausdorff đường tâm so DG0)
| ca | F_max | e | xmin | Hd/ℓ |
|---|---|---|---|---|
| AT2 dg0 h5 / h2.5 | 14,00 / 13,59 | — | 120 / 177,5 | — |
| AT2 cg1 h5 / h2.5 | 13,50 / 13,07 | −3,55 % / −3,84 % | 225 / 205 | 13,67 / 5,65 |
| AT2 cg1nmax h5 / h2.5 | 11,29 / 11,61 | **−19,39 % / −14,62 %** | 115 / 170 | 12,51 / 3,04 |
| AT2 cg1nmean h5 / h2.5 | 13,51 / 13,27 | −3,51 % / −2,37 % | 115 / 182,5 | 3,23 / 1,37 |
| WU dg0 h5 / h2.5 | 8,32 / 8,15 | — | 125 / 122,5 | — |
| WU cg1 h5 / h2.5 | 9,45 / 8,65 | +13,54 % / +6,16 % | 230 / 160 | 13,47 / 14,41 |
| WU cg1nmax h5 / h2.5 | 7,34 / 7,45 | **−11,84 % / −8,52 %** | 115 / 115 | 3,00 / 0,75 |
| WU cg1nmean h5 / h2.5 | 8,28 / 8,10 | −0,53 % / −0,52 % | 125 / 122,5 | 0,70 / 0,28 |

Đường DG0 (cả AT2 và WU, cả hai lưới): khởi đúng ở góc lõm (y_c(240) = 250,0–252,5), đi gần ngang về trái, hơi lên (y ≤ 268 trong vùng d ≥ 0,95; góc khớp 11–15° ở x 200–240, ≈ 0–4° ở x 100–150).
Đường cg1, lưới h5 (AT2 và WU): vết đi **thẳng đứng từ góc lên mép trên** (vùng d ≥ 0,95: x 225–300, y 250–500), cắt rời cánh tay. Đây là cơ chế phá hoại khác hẳn, F cuối ≈ 0. Ở h2.5, cg1 cũng rẽ lên mạnh (AT2: góc 54°, y_c(240) = 270; WU: y tới 420).

## Phán quyết (luật ghi trước)
- **P1 (DG0 với thí nghiệm): "chưa đủ".** (a) khởi ở góc: đạt ở cả 4 ca DG0. (c) đi lên vừa phải: phần đã có phù hợp (đi lên, < 20 mm). (b) băng qua chân đứng: **không đạt** do luật dừng. So tải với thí nghiệm: không phán quyết, vì không có số thí nghiệm (xem GHI-TRUOC). Chỉ ghi để đối chiếu sau: WU dg0 (vật liệu Winkler thật) F_max 8,15–8,32 kN tại u ≈ 0,17 mm.
- **P2 (cg1 lệch đường): XÁC NHẬN.** AT2: Hd 13,7ℓ / 5,7ℓ, cả hai > 2ℓ (ở h2.5 chỉ đo trên đoạn ngắn). Kèm theo, WU: 13,5ℓ / 14,4ℓ. Tải cg1 lẫn dấu: AT2 −3,6/−3,8 % (lẫn), WU +13,5/+6,2 % (lệch dương).
- **P3 (cg1nmax hụt tải cùng dấu Phát hiện 2): XÁC NHẬN.** AT2 −19,4 % / −14,6 %, WU −11,8 % / −8,5 %, đều < −5 % ở cả hai lưới; |e| giảm khi làm mịn (như SENT). Đường cg1nmax: AT2 lệch (12,5ℓ / 3,0ℓ; h5 đi chéo 42–45°), WU lẫn → không lệch (3,0ℓ → 0,75ℓ).
- cg1nmean (báo cùng ngưỡng): AT2 lẫn (−3,5 / −2,4 %), WU khớp (−0,5 / −0,5 %); đường bám DG0 (Hd ≤ 1,4ℓ trừ AT2 h5 3,2ℓ). Xu thế h/ℓ 0,5 → 0,25: |e| và Hd của cg1nmax và cg1nmean đều giảm (hội tụ về DG0). Riêng cg1 không giảm Hd ở WU.

## Hạn chế, việc nên làm tiếp
1. Luật dừng F < 25 % cắt vết ở giữa chân đứng. Muốn so đường với thí nghiệm cần chạy lại với luật dừng theo hình học (`--xcat`) và bỏ ngưỡng 25 %, có điểm kiểm cho AT2 h2.5.
2. Dải thí nghiệm định lượng (tải và đường) vẫn thiếu. Cần số hoá hình trong Winkler et al. 2004 trước khi phán "trong dải".
3. Hd ở AT2 h2.5 đo trên đoạn vết ngắn (x ≥ 170–205 mm).
Không viết vào bản thảo.

## Bổ sung 13-X2: vá P1 (11/12/2026)
Ghi trước: mục "Bổ sung 13-X2" trong GHI-TRUOC (commit d20df2a). Run 48858598157: DG0, h/ℓ = 0,5, `--fstop 0.05`, đối số còn lại như 13-X. Tệp: `chay/{log,loaddisp,duong}_X2_*`.

| ca | F_max (kN) | u đỉnh | dừng | xmin (d ≥ 0,95) | y(240) | y(125) | y(30) | góc 200–240 / 100–150 / 30–70 |
|---|---|---|---|---|---|---|---|---|
| X2 WU dg0 h5 | 8,32 | 0,170 | hết u = 1,0 mm (bước 500), F cuối 1,58 kN (19 %) | 40 mm | 250,0 | 262,5 | 262,5 | 14° / 0° / 0° |
| X2 AT2 dg0 h5 | 14,00 | 0,256 | vết tới x ≤ 30 (bước 442) | 30 mm | 250,0 | 257,5 | 257,5 | 12° / 0° / 0° |

F_max và u đỉnh trùng 13-X (đỉnh không phụ thuộc luật dừng, như đã ghi trước). Đường nứt DG0 khởi ở góc lõm, lên khoảng 12–14° trong 50 mm đầu, rồi chạy gần ngang ở y ≈ 255–265 mm về mép trái. AT2 tới x = 30 mm. WU dừng ở x = 40 mm (d = 0,82 tại x = 30, 0,45 tại x = 20) vì hết u: lực còn 19 % đỉnh và vết bò rất chậm.

**Số thí nghiệm văn bản:** dải tải đỉnh 7–8 kN (Zhang & Tang, SSRN 7162513, 2026, bản thảo, trích Winkler). Dải đường nứt không có số trong văn bản: chỉ có mô tả "curves upward" / "slight upward curvature".

**Phán quyết P1 (luật bổ sung):**
- Tải, WU: 8,32 kN (h5); 8,15 kN (h2.5, 13-X) → **"gần dải"** (trên mép 8 kN 4,0 % / 1,9 %, trong ±10 %). Phán quyết hậu nghiệm với số đã thấy (đã công khai trong GHI-TRUOC), dựa trên một nguồn thứ cấp chưa bình duyệt. AT2 14,0 kN chỉ báo kèm (≈ 1,75× mép trên; F_max AT2 phụ thuộc ℓ = 10 mm).
- Đường, so định tính: AT2 DG0 → **"phù hợp định tính với mô tả thí nghiệm"** (a đạt, b đạt xmin = 30, c đạt y(30) − 250 = 7,5 mm). WU DG0 → **"chưa đủ"** (a, c đạt; b thiếu: xmin = 40 > 30, hết u). Cả hai có dạng "lên nhẹ rồi gần ngang", khớp chữ "slight upward curvature". Không có số để phán "trong dải".
- Tổng: P1 = **"so định tính đường nứt: phù hợp (AT2), gần phù hợp (WU, thiếu 10 mm); tải WU gần dải 7–8 kN (nguồn văn bản yếu)"**. Đóng vòng tại đây theo yêu cầu.
