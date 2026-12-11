# Vòng 12-Q — kết quả: bộ kiểm 5 bước §7.1 chạy "mù" trên hai mã công khai (11/12/2026)

Ghi trước: `GHI-TRUOC.md` (commit 6f656d4, trước mọi lần chạy). Mã ngoài: `ma-ngoai/` (M1 `forum19720/slit_forum.py`,
M2 `pfx/` = PhaseFieldX 0.4.1 MIT + `chay_pfx.py`). Log, tải, góc: `chay/`. Workflow `.github/workflows/vong12-Q.yml`;
run 48626582392 (M1 ×4), 48638672555 (M2 ×4), khói 48607971672 / 48638659725. DOLFINx 0.11.0.post0, PETSc 3.25.

## Bảng

| Mã | Lưới | F_max gốc | F_max DG0 | e | θ gốc (6ℓ) | θ DG0 | Δθ | Bước iii | Bước iv |
|---|---|---|---|---|---|---|---|---|---|
| M1 forum #19720 (P1 interpolate + max nút) | nx200 | 718,24 N | 739,59 N | −2,89 % | −33,18° | −0,04° | −33,14° | nghiêng | lẫn |
| M1 | nx400 | 722,53 N | 716,11 N | +0,90 % | −18,10° | −0,14° | −17,96° | nghiêng | khớp |
| M2 PhaseFieldX (chiếu L2 lên Q1 + max nút) | nx200 | 738,35 N/mm | 767,73 N/mm | −3,83 % | 0,00° | 0,00° | 0,00° | thẳng | lẫn |
| M2 | nx400 | 715,48 N/mm¹ | 733,29 N/mm | −2,43 % | 0,00° | 0,00° | 0,00° | thẳng | lẫn |

¹ ca bị cắt ở 330 phút (EXIT 124) sau đỉnh, tải cuối 260,9 N/mm = 36 % F_max < 0,5 F_max → F_max hợp lệ theo luật ghi trước.

Bước v (độ trôi tham chiếu DG0 khi h/2): M1 −3,17 %, M2 −4,49 %.
Phụ — tham chiếu qua mã khác: M2-DG0 so DG0 của benchmark_A: 767,73 / 768,10 (−0,05 %), 733,29 / 733,41 (−0,02 %) → tái lập.
Đối chiếu số chiếu L2 của bài: M2 e − e_bài = +0,09 điểm % (nx200, −3,83 vs −3,92), +0,05 điểm % (nx400, −2,43 vs −2,48).

## Từng bước: làm được không, công sức, phát hiện

| Bước §7.1 | M1 (forum #19720) | M2 (PhaseFieldX 0.4.1) |
|---|---|---|
| (i) khe hình học | Có, thay hàm sinh lưới gmsh bằng lưới tam giác có cấu trúc nhân đôi nút trên khe (~50 dòng) + bỏ 4 dòng khởi tạo vết nứt (φ = 1, H = 1e10) | Có, toàn bộ ở driver phía người dùng (lưới Q1 khe, ~40 dòng); thư viện không cần sửa |
| (ii) cùng lưới, gốc vs DG0 | Có, 6 dòng (chép đúng các dòng "# FIX:" của `fixed_lu.py`) | Có, 8 dòng trong `solver_history.py` (H, V_c, V_n trên DG0; nội suy ψ⁺ tại tâm ô thay `project`) + 12 dòng đầu ra (Φ, phản lực) |
| (iii) so θ | Có, `measure_kink.py` đọc thẳng | Có với một bước thêm: Φ của PhaseFieldX vượt 1 (max 1,0005–1,006, thư viện không kẹp), công cụ đo từ chối → kẹp Φ về [0,1] trên bản sao rồi đo |
| (iv) so F_max | Có | Có; phản lực của thư viện chỉ chạy 1 tiến trình → thêm phản lực công ảo (chạy song song) |
| (v) lặp ở h/2 | Có (4 nhân, 3,8–4,1 giờ/ca) | Có nhưng sát giới hạn: 1 nhân bắt buộc (phản lực thư viện), 4,8 giờ (DG0) và > 5,5 giờ (gốc, bị cắt sau đỉnh) |
| Thời gian máy | nx200: 50 / 80 phút (gốc / DG0), 1 nhân | nx200: 62 / 63 phút, 1 nhân |
| Công sức người | ~2 giờ (đọc mã, lưới, khói); 0 vòng sửa sau khói | ~2 giờ + 1 vòng sửa (tên lớp `Input` trong driver, ImportError ở khói) |

Nơi lưu H (đọc mã, xác nhận bằng số):
- M1: ψ⁺ (phép tách phổ) `interpolate` vào P1 — mỗi ô ghi giá trị tại đỉnh của nó, ô ghi sau đè ô trước (người ghi cuối,
  phụ thuộc thứ tự ô), rồi H = max(H, ψ) tại nút. Dấu hiệu ghi đè của Phát hiện 1 xuất hiện đúng: nứt nghiêng −33° / −18°,
  độ nghiêng giảm khi h/2 (như bài: −37,8° → −28,2°), DG0 cùng lưới thẳng (|θ| ≤ 0,14°). Tải đỉnh không phát hiện được lỗi này
  (|e| ≤ 2,9 %, đổi dấu giữa hai lưới) — đúng lập luận "kiểm tải bỏ sót lỗi thứ nhất". Ghi chú: cả bốn ca M1 có nhiều bước
  staggered chạm trần 15 vòng của mã (gốc 341 / DG0 262 bước ở nx200; ở nx400 dòng cảnh báo in ×4 tiến trình).
- M2: ψ⁺ (Amor, K = λ+μ) chiếu L2 lên Q1 (hệ toàn cục, không phụ thuộc thứ tự; KSP bcgs+bjacobi dung sai mặc định),
  H = max(V_c, V_n) tại nút. Không ghi đè → nứt thẳng; độ hụt tải −3,83 % / −2,43 % trùng số chiếu L2 của bài trong 0,1 điểm %,
  thu hẹp khi h/2 như bài.
- Biến thể DG0 của mỗi mã thêm được trong ≤ 8 dòng, không chạm phép tính của sơ đồ gốc.

## Phán quyết (theo tiêu chí ghi trước)
- **Bộ kiểm dùng được cho người khác: ĐẠT** — cả năm bước làm được trên cả hai mã, sơ đồ gốc không sửa phép tính, mọi ca cho θ và F_max.
  Hai trở ngại thực tế: công cụ đo góc cần Φ ∈ [0,1] (phải kẹp với mã không kẹp Φ), và bước v ở h = ℓ/4 tốn 4–6 giờ một nhân.
- **Phát hiện 1 lặp lại trên mã thứ hai: ĐẠT** — M1 |Δθ| = 33,1° và 18,0° > 10° ở cả hai lưới, DG0 |θ| < 3°.
  Lặp lại trên một mô hình khác bài (phép tách phổ, đáy ngàm hoàn toàn, tam giác P1, ℓ = 0,015).
- **Hiệu ứng tải lớp (b) lặp lại: ĐẠT** — M2 e < 0 và |e − e_bài| = 0,09 / 0,05 điểm % ≤ 1,5 ở cả hai lưới.
- Kỳ vọng ghi trước: cả ba đúng (M1 nghiêng, |e| ≤ 5 %; M2 thẳng, e âm gần số L2; M2-DG0 tái lập tham chiếu trong 2 %).
- Ngoài phạm vi vòng này: không mã nào trong hai mã là cực đại/trung bình nút, nên độ hụt lớn của Phát hiện 2 (−17 % / −7 %) không được kiểm lại ở đây.

## Một câu đề xuất cho bài
Bộ kiểm năm bước đã được áp nguyên văn lên hai mã DOLFINx công khai của khảo sát S12: mã diễn đàn #19720 cho vết nứt nghiêng −33° và −18° trên khe thẳng trong khi biến thể DG0 cùng lưới thẳng và tải đỉnh lệch dưới 3 %, còn PhaseFieldX 0.4.1 cho vết nứt thẳng, tải đỉnh thấp hơn DG0 3,8 % và 2,4 % (trùng số chiếu L2 của bài trong 0,1 điểm %) và tham chiếu DG0 trùng tham chiếu của bài trong 0,05 %.
