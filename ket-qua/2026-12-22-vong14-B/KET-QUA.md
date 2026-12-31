# Vòng 14-B — kết quả (25/12/2026)

Tiêu chí: `GHI-TRUOC.md`. Bảng đủ cột: `bang.md` (sinh bằng `python3 -I phan_tich.py`). Log: `A_*.log`.
Mã: `code/do_D.py`, cờ `--do-D`, `--refine-box`. Hồi quy `hoi-quy/ket-luan.txt` (run 51036681855): không cờ và
có cờ đều trùng từng byte với main 466e615; 1 nhân = 4 nhân (9·10⁻⁹).

**Trạng thái.** Đủ: SENT (14 ca), surfing h/ℓ ≤ 1/8 (mọi sơ đồ), dg0 và cg1nmax 1/16.
T14_cg1_nx400 còn chạy phần sau đỉnh; đỉnh đã xác định (bước 542, F cuối < 80 % đỉnh), mọi số lấy tới đỉnh.

## Phán quyết

| # | Câu hỏi | Phán quyết |
|---|---|---|
| 1 | Đẳng thức Δ(E_el+E_s) = F¹Δū − A_u − A_d + D | **KHÉP** ở mọi ca: max\|rc\|/W ≤ 2·10⁻¹³, \|Σρ\|/W ≤ 7·10⁻⁹ |
| 2 | Dấu | D_tach ≤ 0 nhưng không đáng kể; D_luu từng vòng ≥ 0 với cg1nmax, quad, cg1, cg1l2, cg1nmean; có vòng âm với dg0, cg1avg |
| 3 | Lan dừng J = G | \|J/G − 1\| ≤ 3,9 % ở mọi ca trừ quad 1/2 (+6,3 %) |
| 4 | Bậc của D' theo h/ℓ | dg0 KHÔNG GIẢM; quad KHÔNG GIẢM; cg1nmean GIẢM CHẬM (p = 0,62); cg1nmax GIẢM CHẬM (p = 0,36 giữa 1/2 và 1/4; 0,55 giữa 1/4 và 1/8; 0,43 giữa 1/8 và 1/16) |
| 5 | SENT: D tích luỹ xếp hạng độ hụt tải | **XẾP HẠNG ĐƯỢC**: Spearman 0,893 (nx200), 0,964 (nx400), như nhau cho D, D_luu, D−A, ở u* hay ở đỉnh |

## Surfing (cửa sổ bước 61–80; D' = ΣD/Δx_t, đơn vị Gc)

| Cách lưu | D' ở 1/2; 1/4; 1/8 | J/Gc_eff ở 1/2; 1/4; 1/8 | Phán quyết J (ngưỡng 12-G) |
|---|---|---|---|
| cg1nmax | 0,802; 0,563; 0,363 | 0,7375; 0,7642; 0,8208 | SAI |
| cg1nmean | 0,427; 0,253; 0,155 | 1,021; 1,006; 1,011 | lẫn ở 1/2, ĐÚNG ở 1/4, 1/8 |
| quad | 0,046; 0,057; 0,060 | 1,013; 1,017; 1,022 | ĐÚNG ở 1/2, 1/4; lẫn ở 1/8 (+2,2 %) |
| dg0 | 0,092; 0,077; 0,070 | 0,972; 0,994; 1,011 | lẫn ở 1/2, ĐÚNG ở 1/4, 1/8 |

dg0 ở 1/16: D' = 0,066, J/Gc_eff = 1,022 (lẫn, +2,2 %), p giữa 1/8 và 1/16 = 0,03.
cg1nmax ở 1/16: D' = 0,262, J/Gc_eff = 0,883 (vẫn SAI), p giữa 1/8 và 1/16 = 0,43.

- Mọi ca trong bảng đạt điều kiện dừng (trôi J ≤ 0,25 %, đỉnh tiến ≥ 0,047).
- J ở 1/2 trùng 12-G tới 4 chữ số. Lưới hộp ở 1/4 trùng lưới đều nx400 của 12-G (lệch ≤ 0,0004).
- cg1nmax 1/8 (hộp dài 0,46–0,80): trôi J 0,02 %, đỉnh tiến 0,050, δ = 0,341, J/G − 1 = −0,9 %. Hộp ngắn cho
  cùng số (0,363; 0,821).
- cg1nmean: J đúng trong 2 % dù D' = 0,15–0,43 Gc, vì bề mặt thừa (E_s' = 1,37; 1,24; 1,17 Gc_eff) bù D.
  J đúng không đủ để nói cách lưu đúng.

**D_nho và D_map.** Log không có H_q (cực đại theo vòng của ψ0+ tại điểm cầu phương) nên KHÔNG tách được trực
tiếp. Chỉ với quad thì D_luu = D_nho (0,046; 0,057; 0,060 Gc). Ước lượng, giả định D_nho như nhau giữa các cách
lưu (chưa kiểm): D_map ≈ D_luu − D_luu(quad) cho cg1nmax 0,756; 0,506; 0,303, cg1nmean 0,381; 0,196;
0,095, dg0 0,046; 0,020; 0,010. Muốn đo thật phải thêm một trường H_q vào `do_D.py` và chạy lại.

## SENT (D tính theo % công ngoài tại đỉnh của từng ca)

| Cách lưu | hụt F_max nx200; nx400 | ΣD nx200; nx400 | Σ(D−A) nx200; nx400 |
|---|---|---|---|
| cg1nmax | 16,88; 13,76 % | +0,76; +0,44 | +0,54; +0,22 |
| cg1nmean | 7,03; 5,33 % | +0,19; +0,11 | −0,01; −0,09 |
| cg1l2 | 3,91; 2,48 % | +0,01; +0,00 | −0,18; −0,19 |
| cg1 | 3,73; 3,21 % | +0,24; +0,12 | +0,05; −0,08 |
| quad | 3,23; 2,17 % | +0,00; −0,00 | −0,19; −0,19 |
| dg0 | 0 | −0,11; −0,06 | −0,29; −0,25 |
| cg1avg | −1,87; −0,77 % | −0,13; −0,07 | −0,31; −0,25 |

F_max: nx200 768,10 (dg0) và nx400 733,41 N/mm. D chỉ 0,4–0,8 % công ngoài ở cực đại nút trong khi tải hụt
14–17 %: D là dấu hiệu xếp hạng, KHÔNG phải lượng năng lượng giải thích độ hụt.

## Bộ giải hư hỏng chạm trần 40 vòng (SNES −5), số bước / tổng số bước

| Ca | số bước | Ca | số bước |
|---|---|---|---|
| surfing 1/2 và 1/4, mọi sơ đồ; cg1nmax 1/4 hộp dài | 0 | S14_dg0_hl8 | 73/80 |
| S14_cg1nmean_hl8 | 77/80 | S14_quad_hl8 | 77/80 |
| S14_cg1nmax_hl8 (hộp ngắn) | 77/80 | S14b_cg1nmax_hl8 | 78/80 |
| S14_dg0_hl16 | 66/80 | S14b_cg1nmax_hl16 | 63/80 |
| SENT nx200, mọi sơ đồ | 0 | SENT nx400 | 1–3 mỗi ca (cg1avg 0) |

Ở lưới hộp 1/8 gần như mọi bước chạm trần. Đẳng thức vẫn khép (nó không cần nghiệm d hội tụ); A_d ≥ 0 ở mọi
vòng (nhỏ nhất −9·10⁻¹⁶, làm tròn). Chưa kiểm J và D' ở 1/8 thay đổi bao nhiêu nếu nâng `--dmaxit`.

## Đối chiếu từng dự đoán ghi trước

| Dự đoán | Kết quả | Đúng/sai |
|---|---|---|
| Khép, rc < 10⁻⁸ (bổ sung) | ≤ 2·10⁻¹³ | đúng |
| cg1nmax: D_luu > 0, D > 0 mọi lưới; \|D_tach\| ≤ 0,1 D_luu | đúng ở surfing và SENT | đúng tới 1/16 |
| dg0, quad, cg1nmean: D > 0 nhưng nhỏ hơn cg1nmax | surfing: đúng. SENT: dg0 D < 0; quad D ≈ 0, âm ở u* | đúng ở surfing, SAI ở SENT cho dg0, quad |
| D_luu từng vòng: cg1nmax, quad ≥ 0; dg0, cg1avg có thể âm | đúng như vậy | đúng |
| J/Gc_eff = e_s − δ trong 5 % | đúng trừ quad 1/2 (6,5 %) | SAI một ca |
| \|J/G − 1\| ≤ 6 % (bổ sung) | đúng trừ quad 1/2 (6,3 %) | SAI một ca |
| δ: cg1nmax 0,5–0,75; cg1nmean 0,2–0,35; dg0, quad ≤ 0,12 (h/ℓ 1/2, 1/4) | 0,64; 0,50 / 0,34; 0,22 / ≤ 0,074 | đúng |
| Bậc, ghi lần đầu: cg1nmax KHÔNG GIẢM | p = 0,36; 0,55 | SAI |
| Bậc, ghi lần đầu: dg0 GIẢM | p = 0,05 | SAI |
| Bậc, bổ sung: cg1nmax GIẢM CHẬM, p ≈ 0,6 | p = 0,36; 0,55 | đúng (cặp 1/4–1/8) |
| D' cg1nmax 0,831; 0,539; 0,361 | 0,802; 0,563; 0,363 | lệch ≤ 4,5 % |
| J cg1nmax 0,748; 0,769; 0,822 | 0,7375; 0,7642; 0,8208 | lệch ≤ 0,011 |
| D' cg1nmean 0,385; 0,233; 0,148 | 0,427; 0,253; 0,155 | lệch 5–11 % |
| J cg1nmean 1,019; 1,004; 1,009 | 1,021; 1,006; 1,011 | đúng tới 0,002 |
| D' quad 0,051; 0,059; 0,062; J 1,019; 1,017; 1,021 | 0,046; 0,057; 0,060; 1,013; 1,017; 1,022 | lệch ≤ 0,005 Gc, ≤ 0,006 |
| D' dg0 0,082; 0,074; 0,068; J 0,988; 0,996; 1,010 | 0,092; 0,077; 0,070; 0,972; 0,994; 1,011 | lệch ≤ 0,010 Gc; J lệch 0,016 ở 1/2 |
| (D' − A') ở 1/8: cg1nmean 0,129 (0,10–0,20) | 0,149 | trong khoảng |
| (D' − A') ở 1/8: cg1nmax 0,345 (0,30–0,42) | 0,357 | trong khoảng |
| dg0 1/16: D' ≈ 0,065 | 0,066 | đúng |
| dg0 1/16: J/Gc_eff trong 0,98–1,02 | 1,022 | SAI (lệch nhẹ) |
| cg1nmax 1/16: D' ≈ 0,23 (0,19–0,27) | 0,262 | trong khoảng |
| cg1nmax 1/16: J/Gc_eff ≈ 0,87 (0,84–0,91) | 0,883 | trong khoảng |
| SENT: D − A lớn nhất ở cg1nmax, dg0 ≤ 0, Spearman ≥ 0,89 | 0,893; 0,964 | đúng |

## Đổi so với kế hoạch (đã ghi trong GHI-TRUOC)
1. D cộng theo vòng so le, không theo bước tải (việc A), trước khi có số.
2. `--maxbad 100000` cho surfing (SNES −5 ở lưới hộp làm mã tự dừng ở bước 24–29).
3. cg1nmax ≥ 1/4 chạy lại với hộp 0,46–0,80 vì đỉnh ra khỏi hộp 0,72 ở 1/4.
4. cg1nmax 1/16 chạy nối hai run (51199169628 đạt 67/80; 51648286146 chạy tiếp từ điểm kiểm qua input `tu_run`).
