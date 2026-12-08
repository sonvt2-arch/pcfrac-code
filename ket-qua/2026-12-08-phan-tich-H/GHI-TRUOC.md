# GHI TRƯỚC (viết trước khi tính) — phân tích nơi lưu H

## Dữ liệu có / thiếu
- `truong/*.h5` chỉ có trường `damage` ở bước cuối (sau đỉnh): KHÔNG có trường H. Không dựng lại được H(x,y) trên dải |y−0,5| ≤ 2ℓ, x ≥ 0,5.
- Có sẵn mỗi bước (`B_<tag>/*_buoc.txt`): intH_T, intH_B = ∫H dΩ trên hộp R = {0,5 ≤ x ≤ 0,5+4ℓ, |y−0,5| ≤ 4ℓ}, nửa trên / nửa dưới (cùng quy tắc cầu phương của từng cách lưu). Đây là thay thế duy nhất.
- Quyết định (phương án khuyến nghị: làm phần có thể): dùng I_H = intH_T + intH_B trên R làm đại lượng so sánh; H trung bình = I_H / |R| (|R| = 32 ℓ², như nhau mọi cách lưu nên xếp hạng trùng I_H). Lệch với yêu cầu: hộp R (4ℓ, không phải dải 2ℓ, x phía trước đầu khe tối đa 4ℓ) thay cho dải x ≥ 0,5.
- Phạm vi: nx200 và nx400, 1 nhân, 6 cách lưu: dg0, cg1, cg1l2, cg1avg, cg1nmax, cg1nmean (thư mục B_KB_*_geo_n1 và B_KB_*_geo_nx400_n1). F_max lấy từ cột F của chính `*_buoc.txt`.

## Định nghĩa
- Bước tham chiếu "trước đỉnh": bước có u gần nhất 0,8·u_đỉnh(DG0) của từng lưới (cùng u cho cả 6 cách lưu). Bước "đỉnh": bước có F lớn nhất của chính từng cách lưu (u đỉnh khác nhau) — ghi thêm; cũng báo I_H tại u_đỉnh(DG0) chung.
- Xếp hạng H: giảm dần (hạng 1 = H lớn nhất). Xếp hạng F_max: tăng dần (hạng 1 = F_max nhỏ nhất). Giả thuyết: H lớn → F_max thấp, nên hai thứ tự phải trùng.
- Tiêu chí "trùng ≥ 5/6": với Spearman ρ giữa hạng H và hạng F_max: 6 cách lưu, ρ ≥ 0,886 (tương đương ≤ 1 hoán vị kề/Σd² ≤ 4) tính là "≥ 5/6 trùng"; "≤ 3/6": ρ ≤ 0,314 (Σd² ≥ 24). Sổ đếm "số cách lưu cùng hạng" cũng báo.
- Kết luận (quy tắc cuối, duy nhất): **ủng hộ** nếu ρ ≥ 0,886 ở cả hai lưới (bước trước đỉnh); **không ủng hộ** nếu ρ ≤ 0,314 ở cả hai lưới; mọi trường hợp khác = **lẫn**.
- Bước đỉnh chỉ dùng để tham khảo, không quyết kết luận.

## (b) Richardson, ba lưới h/ℓ = 0,5; 0,25; 0,125 (r = 2)
- Đại lượng: F_max DG0 (768,10 / 733,41 / 716,74), cực đại nút (638,44 / 632,49 / 644,04), trung bình nút (714,08 / 694,34 / 691,33). (Số nx200/nx400 cực đại/trung bình nút lấy từ yêu cầu; nx800 nhân 4.)
- p = ln[(f2−f1)/(f3−f2)]/ln 2 (f1 thô, f3 mịn); F_∞ = f3 + (f3−f2)/(2^p−1); GCI_fine = Fs·|(f3−f2)/f3|/(2^p−1), Fs = 1,25 nếu p ∈ (0,5; 4), ngoài khoảng đó Fs = 3 (ghi rõ). Nếu dãy không đơn điệu (dấu (f2−f1) ≠ dấu (f3−f2)) thì Richardson không áp dụng được: ghi rõ, và báo F_∞ thay thế bằng f3 với độ bất định = |f3−f2| (không bịa p).
- e(cách lưu) = (F_max − F_∞(DG0))/F_∞(DG0), %, cho lưới mịn nhất có và cho cả ba lưới. Báo độ lệch cực đại nút / trung bình nút so F_∞(DG0) và so DG0 cùng lưới; so với ngưỡng 5 % và 2 %.
