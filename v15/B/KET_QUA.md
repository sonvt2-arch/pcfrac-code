# Phần B: kết quả (`ket_qua/doi_chieu_B*.csv`)

| tiêu chí | kết luận | số chính |
|---|---|---|
| B1 hụt bằng nhau | **TRƯỢT** | cực đại nút 14/15 trong 3 điểm; N3 (SENT a/W = 0,7), h/ℓ = 1/2: −4,48. Ở 1/8 lệch ≤ 0,52. Trung bình nút (phụ) 14/15: N5, 1/4: −4,50 |
| B2 luật chuyển giao, 1/8 | **ĐẠT** | tải lệch ≤ 2,33 %, e ≤ 0,98 điểm (trung bình nút: 2,20 %; 0,46) |
| B3 Q1: cực đại nút k2n < 1 mọi lưới? | **Không** | 0,950; 0,876; 0,890; 0,941; **1,065** (1/2…1/32) |
| B3 Q2: DG0 tiến về 1? | **TRƯỢT** | 1,152; 1,080; 1,053; 1,054; **1,117** |
| B4 AT1 | **ĐẠT** | SENT pf2d −21,97; −17,16; −12,87 (DOLFINx −21,91; −17,41 ở 1/2, 1/4). N1 lệch ≤ 0,09; N4 ≤ 1,48 |

Phụ của B2 ở 1/2, 1/4 (hằng số v14): tải ≤ 3,69 % (trung bình nút 4,78); e vượt 3 điểm ở N3 1/2 (−3,89) và N5 1/4 (−3,44).

**S29, d = 1:** điểm cầu phương và L2 trùng DG0 ở 1/16 (k2n 1,054); trung bình nút 1,162; 1,076; 1,048; 1,049.

**Bổ sung sau khi khóa** (phần A đề nghị chuẩn κ²/(1 + h/ℓ); B không tự kiểm): DG0 0,960; 0,972; 0,994; 1,023; 1,100. Cực đại nút 0,792; 0,788; 0,841; 0,913; 1,049.

**Chẩn đoán 1/32 (ngoài tiêu chí):** dung sai 1e-7 và tăng tải đơn điệu cho cùng κ (lệch ≤ 0,005). Nguyên nhân κ tăng ở 1/32 **chưa xác định**.

## Lỗi trong v14, cần sửa trong bài
CT: lực đặt ở nút gần nhất, độ mềm nhảy khi a đổi. Ca K6 (T6) đúng ra có F_G = 30,96 (không phải 32,16), x = 0,031 (không phải 0,347; lưới đều độc lập cho 0,033). Chạy lại: luật lệch −0,05 % (DG0), −1,47 % (cực đại nút), e lệch −1,18 điểm, thay cho 39 %, 57 %, 9,4. K6 **nằm trong điều kiện và đạt**. Phải sửa Bảng 5, S30 và câu "Outside its condition the law fails". Sửa ở `code/ketcau.py`.

## Câu đề nghị đưa vào bài
- "In five further specimens at h/ℓ = 1/2, 1/4 and 1/8, the deficit of the nodal maximum was within 3 percentage points of that of the SENT plate in 14 of 15 runs; the exception was a deeply notched plate at h/ℓ = 1/2 (4.5 points)."
- "At h/ℓ = 1/8 the transfer law predicted the loads of these specimens within 2.4%."
- "With d = 1 on the crack faces, κ² divided by 1 + h/ℓ is 0.99 for DG0 at h/ℓ = 1/8 but rises to 1.10 at 1/32."
- "With AT1, two specimens matched the SENT deficit within 1.5 points."
- Outside the condition: chỉ còn T8: "the computed loads exceed the law by 12% and 17%, and e differs by 3.6 points."

## Giới hạn
Mode I, pf2d. Lệch N5 ở 1/4 chưa giải thích. AT1 chỉ hai hình. Sửa lưới CT làm sau khi khóa.
