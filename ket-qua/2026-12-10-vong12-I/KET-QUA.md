# Vòng 12-I — độ nhạy thuật toán của độ hụt cực đại nút: KẾT QUẢ (11/12/2026)

Quy tắc: `GHI-TRUOC.md` (không đổi sau khi thấy số). nx200, khe hình học, AT2 ℓ 0,01. Log/loaddisp/goc: `ket-qua/2026-11-24-vong11-D/*L12I_*`.
F_max bằng `code/tai_khoi_nut.py` (F_init δ 0,10 trùng F_max ở cả 15 ca). Mốc (amor, bước 1e-5, dung sai 1e-6): DG0 768,10; e₀ cg1nmax −16,88 %, cg1nmean −7,03 %.
e = (F_S − F_DG0)/F_DG0 với DG0 cùng biến thể; Δe = e − e₀ (điểm %). Bền: |Δe| < 1 và e < 0; không bền: |Δe| > 3 hoặc e ≥ 0; còn lại lẫn.

| biến thể | F_DG0 | dịch DG0 | F cg1nmax | e cg1nmax | Δe | phán quyết | F cg1nmean | e cg1nmean | Δe | phán quyết | θ 6ℓ (DG0/nmax/nmean) |
|---|---|---|---|---|---|---|---|---|---|---|---|
| SP (spectral) | 777.85 | +1.27 % | 655.51 | -15.73 % | +1.15 | lẫn | 727.56 | -6.47 % | +0.56 | bền | 0.01o/0.00o/0.00o |
| IS (không tách (full)) | 768.06 | -0.00 % | 638.26 | -16.90 % | -0.02 | bền | 713.65 | -7.08 % | -0.05 | bền | 0.01o/0.00o/0.00o |
| DTH (bước ×0,5) | 768.12 | +0.00 % | 638.52 | -16.87 % | +0.01 | bền | 714.17 | -7.02 % | +0.01 | bền | 0.01o/0.00o/0.00o |
| DT2 (bước ×2) | 768.11 | +0.00 % | 638.33 | -16.90 % | -0.02 | bền | 713.96 | -7.05 % | -0.02 | bền | 0.05o/0.00o/0.00o |
| TOL (dung sai ×0,1) | 768.10 | -0.00 % | 638.44 | -16.88 % | -0.00 | bền | 714.08 | -7.03 % | -0.00 | bền | -0.03o/0.00o/0.00o |

Kèm: TOL thắt dung sai thật (tổng số vòng staggered DG0 5053 → 6243, cg1nmax 4781 → 5771, cg1nmean 6168 → 7346) nhưng F_max đổi < 0,01 N/mm — số tham chiếu đã hội tụ theo dung sai.
DTH/DT2: u_đỉnh dịch ≤ 1 bước, F_max đổi ≤ 0,1 N/mm. IS (không tách) trùng amor đến 0,05 %: ở khe kéo thuần, vùng đầu khe có tr ε > 0 nên phép tách không tác động.
SP dịch cả DG0 (+1,27 %) lẫn hai sơ đồ nút, độ hụt cực đại nút còn −15,73 % (giữ dấu, giảm 1,15 điểm, tức 7 % tương đối). θ 6ℓ ≈ 0° ở mọi ca.

## Phán quyết
- **cg1nmax: lẫn** — bền với không tách, bước tải ×0,5/×2 và dung sai ×0,1 (|Δe| ≤ 0,02 điểm); với tách spectral Δe = +1,15 điểm (ngưỡng bền 1). Dấu âm giữ ở mọi biến thể.
- **cg1nmean: bền** — |Δe| ≤ 0,56 điểm ở cả năm biến thể.

## Đề xuất cho bài
Độ hụt tải đỉnh của đánh giá H tại nút là thuộc tính của nơi đặt H, không phải của bộ giải: bước tải, dung sai staggered và việc tách hay không tách năng lượng không đổi nó quá 0,05 điểm %, còn đổi amor sang spectral chỉ thu cực đại nút từ −16,9 % về −15,7 % và trung bình nút từ −7,0 % về −6,5 %.
