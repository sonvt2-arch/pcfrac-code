# KẾT QUẢ — Vòng 14-C: cực đại nút và DG0 có cùng giới hạn không? (28/12/2026)

Quy tắc và phán quyết: `GHI-TRUOC.md` (ghi 22/12; bổ sung quy trình 27/12). Số: `ngoai_suy_ket_qua.md`,
`tai_khoi_nut.md`. Run Actions: 51028268503 (chuỗi đầu), 52143841011 (chạy nối), 52271642249 (góc từ điểm kiểm).

## Kiểm mã
- Đối chứng k = 1 (chạy lại bằng mã hiện tại): 716,76 / 643,97 / 691,34, **ĐẠT** cả ba cách lưu.
- Điểm kiểm giữa bước (`--ckpt-mid 10`), ca `L14C_KTmid_dg0_k1` dừng giữa bước 547 và 548: F_max lệch bản chạy liền 0
  (ở độ chính xác kép), số vòng cả 551 bước trùng, F mọi bước lệch ≤ 1,3e-9 tương đối. **ĐẠT**.

## F_max (N/mm) và e_k so DG0 cùng lưới
| h đầu khe | DG0 | cực đại nút | e | trung bình nút | e |
|---|---|---|---|---|---|
| ℓ/4 (nx400 đều) | 733,41 | 632,49 | −13,76 % | 694,34 | −5,33 % |
| ℓ/8 | 716,76 | 643,97 | −10,16 % | 691,34 | −3,55 % |
| ℓ/16 | 709,16 | 658,58 | −7,13 % | 693,76 | −2,17 % |
| ℓ/32 | 705,31 | 672,66 | −4,63 % | 696,87 | −1,20 % |
| **ℓ/64** | **703,75** | **683,27** | **−2,91 %** | **699,07** | **−0,66 %** |

F_D∞ (DG0) = 702,18–702,68. Cả ba ca k = 4 đã tụt dưới 0,9·F_max (527,48 ở bước 537; 588,25 ở bước 519; 519,00 ở
bước 533).

## Phán quyết theo quy tắc ghi trước
| cách lưu | khoảng Δ∞ | \|e\| giảm đơn điệu | phán quyết |
|---|---|---|---|
| cực đại nút | [−1,76; +1,93] % | có | **CÙNG GIỚI HẠN (trong 2 %)**; \|e_4\| = 2,91 % > 2 % |
| trung bình nút | [−0,29; +0,31] % | có | **CÙNG GIỚI HẠN (trong 2 %)**; \|e_4\| < 2 % |

## Độ vững của phán quyết cực đại nút: MỎNG (phân tích thêm, không ghi trước)
- Đỉnh DG0 (bước 536) và đỉnh trung bình nút (bước 532) ở k = 4 lấy từ bước **chạm trần 200 vòng staggered** (chưa
  hội tụ). Đỉnh cực đại nút (bước 518, 131 vòng) đã hội tụ theo staggered. Ở k = 1 cả ba đỉnh đều dưới trần.
- Lấy bước hội tụ cuối (DG0 703,21; trung bình nút 698,63): cực đại nút e_4 = −2,84 %, Δ∞ = [−1,54; **+2,15**] %,
  vượt ngưỡng 2 % nên phán quyết thành **CHƯA PHÂN ĐỊNH (không trái với cùng giới hạn)**. Trung bình nút không đổi
  phán quyết (Δ∞ = [−0,13; +0,42] %).
- Khoảng Δ∞ là khoảng giữa các mô hình bậc 0,41 (tự do, k = 2–4), 0,5 và 1, không phải khoảng tin cậy. Bậc địa phương
  của cực đại nút: −0,35 / 0,05 / 0,41, chưa ổn định. Khớp bậc tự do k = 1–4 (chỉ mô tả) cho p = 0,215 và
  F_∞ = 753,7, cao hơn DG0 7 %.
- Cách nói được số đỡ: độ hụt giảm đơn điệu trên 5 lưới, còn 2,9 % ở ℓ/64; ngoại suy bậc 0,4–1 đặt hai giới hạn
  cách nhau khoảng 2 %.

## Bộ giải
| ca k = 4 | số bước | bước chạm trần 200 vòng | bước có SNES=-5 (lời giải d cuối chạm trần 40 vòng Newton) |
|---|---|---|---|
| DG0 | 537 | 536, 537 | 502 |
| cực đại nút | 522 | 519, 520, 521 | 486 |
| trung bình nút | 533 | 532, 533 | 496 |

## Góc θ ở 6ℓ
- Cực đại nút k = 4: **0,00°** (vết chạy tới x = 0,999).
- DG0 và trung bình nút k = 4: ở bước 537 / 533 vết mới tới x ≈ 0,64, **chưa đủ cửa sổ 6ℓ**. Đang chạy tiếp (run
  52272785042); số sẽ bổ sung ở đây.
- k = 1 (đối chứng): |θ| ≤ 0,02°.
