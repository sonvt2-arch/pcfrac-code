# Vòng 13-T — ghi trước: Phát hiện 2 (H cực đại nút / trung bình nút) kiểm lại trên PhaseFieldX (11/12/2026)

Viết và push TRƯỚC khi có bất kỳ số nào của vòng này.

## Câu hỏi
Độ hụt tải đỉnh của Phát hiện 2 (H lưu ở nút, ψ⁺ đánh giá tại nút của từng phần tử kề, gộp bằng MAX → cg1nmax,
hoặc TRUNG BÌNH SỐ HỌC → cg1nmean) có lặp lại trong một mã ngoài (PhaseFieldX 0.4.1, M2 của 12-Q) không?

## Mã
- `ma-ngoai/pfx/` = bản chép nguyên `ket-qua/2026-12-10-vong12-Q/ma-ngoai/pfx/` (12-Q giữ nguyên, không đụng),
  thêm chế độ `PFX_H = nmax | nmean` trong `solver_history.py` (các dòng đánh dấu `# 13T:`; `goc`/`dg0` không đổi lệnh nào).
- Định nghĩa đúng như `_psi_update` của `code/benchmark_A.py` (`--hspace cg1nmax / cg1nmean`): một `Expression` của ψ⁺
  (ở đây `psi_a` của PhaseFieldX, Amor, K = λ+μ) tại điểm nội suy của V_Φ (Q1), `eval` trên mọi ô SỞ HỮU; tại mỗi nút lấy
  max (nmax) hoặc trung bình số học (nmean) qua mọi ô chứa nút; nút ghost gộp về nhân sở hữu (max: alltoall như
  benchmark_A; mean: scatter_reverse cộng rồi chia số ô đếm cùng cách), scatter_forward. Kết quả thay `project(psi_a, V_c)`;
  phần còn lại của thư viện giữ nguyên: H = max(V_c, V_n) trên Q1, V_n cập nhật cuối bước.
- `benchmark_A.py` không sửa.

## Cấu hình (như 12-Q)
Khe hình học, Q1 nx×nx, AT2, Amor, E = 210000, ν = 0,3, Gc = 2,7, ℓ = 0,01, Δu = 1e-5, đáy/đỉnh u_x = 0, dừng sau đỉnh khi
F < 0,2 F_max, max_stagger_iter 200. Ca: nmax, nmean × nx200 (1 nhân), nx400 (4 nhân). Một run Actions (`vong13-T.yml`,
`.github/vong13-T.json`), mỗi job chạy trước một khói nx40 × 4 bước ở 1 nhân và n nhân (ghi tải vào log).
- Chọn 4 nhân cho nx400 (lý do): 12-Q chạy 1 nhân chỉ vì phản lực của thư viện; phản lực công ảo 12-Q chạy song song.
  Ở 1 nhân ca gốc nx400 của 12-Q bị cắt ở 330 phút; 4 nhân để chắc qua đỉnh trong giới hạn 6 giờ. Số nhân không đổi
  F_max đáng kể (11-H: cg1nmean nx400 0,00 %; nmax dùng max nên bất biến phân hoạch tới bit, nmean chỉ khác thứ tự cộng).

## Đại lượng
- e_pfx = F_max(PFX, nmax|nmean) / F_max(PFX, dg0, 12-Q cùng lưới) − 1, với F_dg0 = 767,73 (nx200), 733,29 (nx400) N/mm.
- e_bài (benchmark_A, cùng lưới, so DG0 cùng lưới; 12-R `bang.md`): cg1nmax −16,88 % (nx200), −13,76 % (nx400);
  cg1nmean −7,03 % (nx200), −5,33 % (nx400).
- F_max hợp lệ theo luật 12-Q: đã qua đỉnh và tải cuối < 0,5 F_max (nếu ca bị cắt).
- Phụ: θ (6ℓ) bằng `code/measure_kink.py` sau khi kẹp Φ về [0,1] trên bản sao (Φ PhaseFieldX có thể > 1).

## Phán quyết (ghi trước)
- Mỗi ô (sơ đồ × lưới): **LẶP LẠI** nếu cùng dấu và |e_pfx − e_bài| ≤ 1 điểm %; ngược lại **KHÔNG LẶP LẠI**
  (ghi rõ hướng: hụt nhiều hơn/ít hơn).
- Phát hiện 2 lặp lại trên mã ngoài: **ĐẠT** nếu cả 4 ô lặp lại; **MỘT PHẦN** nếu cùng dấu ở cả 4 ô và thứ tự
  e(nmax) < e(nmean) < e(chiếu L2 của 12-Q) giữ ở cả hai lưới nhưng có ô lệch > 1 điểm %; **KHÔNG ĐẠT** nếu khác.
- Ca không qua đỉnh hợp lệ → ô đó "thiếu dữ liệu", phán quyết tổng không thể ĐẠT.
- Kỳ vọng: ĐẠT (cùng mô hình, DG0 và chiếu L2 của PFX đã trùng bài ≤ 0,1 điểm %); khác biệt duy nhất còn lại là
  hình học ô/thứ tự lắp ráp, không ảnh hưởng nmax/nmean.
