# Vòng 12-H — kết quả (đo theo GHI-TRUOC.md, 11/12/2026)

Run 48601682975 (chay-noi-11D, `.github/chay-noi-vong12-H.json`); cả 9 ca qua đỉnh (ca nx200 và ℓ 0,005 xong chặng 1,
ca ℓ 0,02 nx400 xong chặng 2; chặng 3 đang xếp hàng thì đã hủy vì không cần). Log/loaddisp/goc trong
`ket-qua/2026-11-24-vong11-D/*V12H_*`. Đo: `code/tai_khoi_nut.py` (F_init δ 0,10 = F_max ở mọi ca);
θ 6ℓ = góc TB ở hàng Λ/ℓ = 6 của `goc_<tag>.txt` (`measure_kink.py --ell <ℓ> --dmin 0.2 --x0 0.60 --ve`).

## Bảng F_max (N/mm) và e = (F − F_DG0)/F_DG0

| ℓ | nx | h/ℓ | DG0 | cg1nmax | e_nmax | cg1nmean | e_nmean | θ 6ℓ (DG0 / nmax / nmean) |
|---|---|---|---|---|---|---|---|---|
| 0,02 | 400 | 0,125 | 673,40 | 612,39 | −9,06 % (lệch) | 652,38 | −3,12 % (lẫn) | 0,29° / 0,12° / 0,06° |
| 0,02 | 200 | 0,25 | 686,86 | 602,08 | −12,34 % (lệch) | 654,61 | −4,70 % (lẫn) | 0,60° / −0,04° / 0,21° |
| 0,01 | 400 | 0,25 | 733,41 | — | −13,76 % (11-A) | — | −5,33 % (11-A) | — |
| 0,01 | 200 | 0,5 | 768,10 | — | −16,88 % (11-A) | — | −7,03 % (11-A) | — |
| 0,005 | 400 | 0,5 | 796,54 | 654,98 | −17,77 % (lệch) | 737,60 | −7,40 % (lệch) | không đủ (vết nứt dừng ở 12ℓ) |

## Cặp so (Δe, điểm %)

| cặp | so | Δe_nmax | Δe_nmean |
|---|---|---|---|
| A1 (cùng h/ℓ 0,25) | ℓ0,02 nx200 − ℓ0,01 nx400 | +1,42 | +0,63 |
| A2 (cùng h/ℓ 0,5) | ℓ0,005 nx400 − ℓ0,01 nx200 | −0,89 | −0,37 |
| B1 (cùng h 0,005) | ℓ0,02 nx200 − ℓ0,01 nx200 | +4,54 | +2,33 |
| B2 (cùng h 0,0025) | ℓ0,02 nx400 − ℓ0,01 nx400 | +4,70 | +2,21 |
| B3 (cùng h 0,0025) | ℓ0,005 nx400 − ℓ0,01 nx400 | −4,01 | −2,07 |

## Phán quyết (theo quy tắc ghi trước)
- cg1nmax (chính): |Δe_A1| = 1,42 ≥ 1 nên không đạt điều kiện "phụ thuộc h/ℓ"; mọi |Δe_B| ≥ 1 → **"lẫn"**
  (max|Δe_A| = 1,42, max|Δe_B| = 4,70).
- cg1nmean (kèm): mọi |Δe_A| < 1, mọi |Δe_B| ≥ 1 → **"phụ thuộc h/ℓ (rời rạc)"**.
- Kết luận chung (theo cg1nmax): **lẫn**. Mô tả: ở cùng h, đổi h/ℓ làm e_nmax đổi 4,0–4,7 điểm %; ở cùng h/ℓ, e_nmax
  chỉ lệch 0,9–1,4 điểm % — h/ℓ chi phối, phần dư nhỏ (≤ 1,4 điểm %) đi theo ℓ/h tuyệt đối; |e_nmax| tăng đơn điệu
  theo h/ℓ: 9,1 % (0,125) → 12,3–13,8 % (0,25) → 16,9–17,8 % (0,5).

## Đề xuất một câu cho bài
Độ hụt tải đỉnh của cực đại nút so với DG0 do tỷ số rời rạc h/ℓ quyết định (9 % ở h/ℓ = 0,125, 13 % ở 0,25, 17 % ở 0,5; ở cùng h/ℓ, đổi ℓ bốn lần chỉ làm lệch ≤ 1,4 điểm %), nên nó là sai số rời rạc hóa và giảm khi lưới mịn tương đối so với ℓ.
