# Vòng 12-D2 — kết quả (đo theo GHI-TRUOC.md, 16/12/2026)

Run 49462525735 (`chay-noi-11D.yml`, dolfinx v0.11.0, 4 nhân, 4 chặng), ca `.github/chay-noi-vong12-D3.json`
(như TD2_* của 12-D, `--maxbad 100000`, bỏ `--dmaxit 200`; không đổi mã). Log: `ket-qua/2026-11-24-vong11-D/A_TD3_*`.
Lưới tam giác P1 crossed, khe hình học, kéo, nx400. Cả ba ca qua đỉnh vỡ (F về ≈ 0, không có "NOT A FRACTURE PEAK").

| ca | F_init (δ 0,10) | F_max | bước đỉnh | e_tri so DG0-tri | (A) | e_quad nx400 | e_tri/e_quad | (B) | θ 6ℓ (σ) | bước hỏng tới đỉnh |
|---|---|---|---|---|---|---|---|---|---|---|
| DG0 | 716,52 | 716,52 | 547 | — | — | — | — | — | 0,13° | 408/547 |
| cực đại nút (cg1nmax) | 604,33 | 604,33 | 452 | **−15,66 %** | lệch | −13,76 % | 1,14 | cùng dấu, cùng bậc | 0,17° | 334/452 |
| trung bình nút (cg1nmean, báo kèm) | 719,65 | 719,65 | 550 | +0,44 % | khớp | −5,33 % | −0,08 | khác dấu | 0,13° | 406/550 |

Phán quyết nx400 (cg1nmax): **KHÔNG gắn với phần tử tứ giác** — (A) lệch, (B) cùng dấu, cùng bậc.
Kết luận chung (nx200 12-D: KHÔNG gắn, −18,36 %; nx400: KHÔNG gắn, −15,66 %): **KHÔNG gắn với phần tử tứ giác**.
cg1nmean: khớp DG0 trên tam giác ở cả hai lưới (+1,08 % / +0,44 %), nên phần hụt của trung bình nút trên tứ giác gắn với lưới tứ giác.
Báo kèm: F_max DG0 tam giác nx400 thấp hơn DG0 tứ giác nx400 2,30 % (716,52 so 733,41).

## Lưu ý (không đổi phán quyết theo quy tắc ghi trước)
- Bước hỏng SNES=-5 của bài toán hư hỏng chiếm 73–75 % số bước tới đỉnh ở cả ba ca (nx200 không có bước nào). Lặp cuối được giữ
  (kẹp d_old ≤ d ≤ 1), không hoàn tác. Giả thuyết "sàn làm tròn trên atol 1e-10" khớp với việc trần 40 hay 200 vòng cho cùng số
  bước hỏng ở 12-D, nhưng không đo phần dư trực tiếp. Ba ca chịu cùng điều kiện nên so sánh trong cùng lưới vẫn cân; số tuyệt đối
  nx400 tam giác kém tin hơn nx200.
- Gần đỉnh vòng so le chạm trần 200 (chậm: ~30 bước/chặng), dg0 cần 4 chặng.

**Đề xuất cho bài:** Độ hụt tải đỉnh của cực đại nút so với DG0 còn nguyên trên lưới tam giác P1 ở cả hai kích thước
(−18,4 % nx200, −15,7 % nx400; Q1: −16,9 % / −13,8 %), nên không phải hiện tượng riêng của phần tử tứ giác.
