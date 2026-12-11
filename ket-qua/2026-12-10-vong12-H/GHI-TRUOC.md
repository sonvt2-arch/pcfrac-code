# Vòng 12-H — độ nhạy theo ℓ và h/ℓ của độ hụt cực đại nút (ghi trước, 10/12/2026)

Câu hỏi: độ hụt tải đỉnh của cực đại nút (cg1nmax) so với DG0 — và của trung bình nút (cg1nmean) — phụ thuộc
tỷ số rời rạc h/ℓ hay kích thước phần tử tuyệt đối h?

## Mã
Không sửa mã (chỉ đổi `--ell`, `--nx`, `--umax/--steps`). Không cần hồi quy.

## Ca (ghi trước)
Danh sách `.github/chay-noi-vong12-H.json`, workflow `chay-noi-11D.yml` (log vào `ket-qua/2026-11-24-vong11-D`,
artifact `ck11d-<tag>`), tag tiền tố `V12H_`. Args như KB_*_geo (vòng 11-A) với các khác biệt:
`--ell`, `--nx`; ℓ = 0,005 dùng `--umax 0.012 --steps 1200` (giữ nguyên bước tải sau u1, chừa đỉnh dời);
`--maxbad 100000`; `--dung-tip 12` (dừng khi a_tip ≥ 12ℓ VÀ đã sụt ≥ 10 % — chỉ cắt đuôi sau đỉnh, không đổi
các bước trước đó nên không đổi F_max); ca nx400 chạy 4 nhân (11-H: n1 = n4).

| ℓ | nx | h/ℓ | ca mới (dg0, cg1nmax, cg1nmean) | tham chiếu đã có |
|---|---|---|---|---|
| 0,02 | 200 | 0,25 | V12H_*_e002_nx200_n1 | — |
| 0,02 | 400 | 0,125 | V12H_*_e002_nx400_n4 | — |
| 0,005 | 400 | 0,5 | V12H_*_e0005_nx400_n4 | — |
| 0,01 | 400 | 0,25 | — | 11-A: DG0 733,41; nmax −13,76 %; nmean −5,33 % |
| 0,01 | 200 | 0,5 | — | 11-A: DG0 768,10; nmax −16,88 %; nmean −7,03 % |

ℓ = 0,005 với nx800 (h/ℓ 0,25): BỎ — nx800 ℓ 0,01 đã cần ~9 chặng × 5,3 h (11-D); ℓ 0,005 cần thêm bước tải.

## Đo (không đổi sau khi thấy số)
- F_init (δ 0,10) và F_max: `code/tai_khoi_nut.py`; θ 6ℓ: `code/measure_kink.py --ell <ℓ của ca> --dmin 0.2 --x0 0.60 --ve`
  (θ báo kèm, không vào phán quyết).
- e = (F_max − F_DG0)/F_DG0, DG0 cùng ℓ và cùng lưới. Phân loại từng ca: |e| < 2 % khớp DG0, |e| > 5 % lệch, còn lại lẫn.
- Cặp so (Δe = chênh e, điểm %), làm riêng cho cg1nmax (chính) và cg1nmean:
  - Cùng h/ℓ, khác h: A1 = (ℓ0,02 nx200) vs (ℓ0,01 nx400) [h/ℓ 0,25]; A2 = (ℓ0,005 nx400) vs (ℓ0,01 nx200) [h/ℓ 0,5].
  - Cùng h, khác h/ℓ: B1 = (ℓ0,02 nx200) vs (ℓ0,01 nx200) [h 0,005]; B2 = (ℓ0,02 nx400) vs (ℓ0,01 nx400);
    B3 = (ℓ0,005 nx400) vs (ℓ0,01 nx400) [h 0,0025].
- Phán quyết (mỗi phương án H):
  - mọi |Δe_A| < 1 và có ít nhất một |Δe_B| ≥ 1 → **"phụ thuộc h/ℓ (rời rạc)"**;
  - mọi |Δe_B| < 1 và có ít nhất một |Δe_A| ≥ 1 → **"phụ thuộc h tuyệt đối"**;
  - mọi |Δe| < 1 → **"không nhạy (e gần hằng trong dải)"**;
  - còn lại → **"lẫn"**; báo kèm max|Δe_A| và max|Δe_B| (mô tả, không đổi phán quyết).
- Kết luận chung dựa trên cg1nmax; cg1nmean báo kèm. Ca không xong (chưa qua đỉnh): báo, cặp liên quan bỏ khỏi phán
  quyết (phán quyết dựa trên các cặp còn lại nếu còn ≥ 1 cặp A và ≥ 1 cặp B, không thì "chưa đủ"). Không viết vào bài báo.

## Theo dõi
Run chính: 48601682975 (chặng 1 bắt đầu 10/12 17:16 UTC, 9 ca đang chạy).
Xong 11/12: 9 ca qua đỉnh; chặng 3 (xếp hàng) đã hủy 07:20 UTC. Kết quả: KET-QUA.md.
