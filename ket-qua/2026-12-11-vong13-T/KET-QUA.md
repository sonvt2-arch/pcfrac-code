# Vòng 13-T — kết quả: Phát hiện 2 (H cực đại nút / trung bình nút) trên PhaseFieldX (11/12/2026)

Ghi trước: `GHI-TRUOC.md` (commit 0198ecc, trước mọi lần chạy). Mã: `ma-ngoai/pfx/` (PhaseFieldX 0.4.1 bản 12-Q +
`PFX_H = nmax | nmean`, dòng `# 13T:` trong `solver_history.py`). Workflow `.github/workflows/vong13-T.yml`.
Run 48762394780 (nx200 ×2), 48823900075 (nx400 ×2, chạy lại). DOLFINx 0.11.0.post0, PETSc 3.25.1. `benchmark_A.py` không sửa.

## Bảng (e so DG0 PhaseFieldX cùng lưới của 12-Q: 767,73 / 733,29 N/mm)

| Sơ đồ | Lưới | Nhân | F_max PFX (N/mm) | e_pfx | e_bài | e_pfx − e_bài | Phán quyết ô | θ 6ℓ (kẹp Φ) | Thời gian |
|---|---|---|---|---|---|---|---|---|---|
| nmax (≙ cg1nmax) | nx200 | 1 | 639,60 | −16,69 % | −16,88 % | +0,19 điểm | **LẶP LẠI** | 0,00° | 71 phút |
| nmean (≙ cg1nmean) | nx200 | 1 | 715,30 | −6,83 % | −7,03 % | +0,20 điểm | **LẶP LẠI** | 0,00° | ~70 phút |
| nmax | nx400 | 4 | 633,21 | −13,65 % | −13,76 % | +0,11 điểm | **LẶP LẠI** | −0,01° | 121 phút |
| nmean | nx400 | 4 | 695,43 | −5,16 % | −5,33 % | +0,17 điểm | **LẶP LẠI** | 0,00° | 159 phút |

- Cả 4 ca qua đỉnh và dừng theo luật (F < 0,2 F_max), F_max hợp lệ.
- So thẳng F_max với benchmark_A cùng sơ đồ/lưới (638,44 / 714,08 / 632,49 / 694,34): +0,18 / +0,17 / +0,11 / +0,16 %.
  So DG0 của bài thay vì DG0 PFX: e = −16,73 / −6,87 / −13,66 / −5,18 % (không đổi phán quyết).
- Thứ tự e(nmax) < e(nmean) < e(chiếu L2, 12-Q: −3,83 / −2,43 %) giữ ở cả hai lưới; độ hụt thu hẹp khi h/2 như bài.
- Khói nx40 × 4 bước: tải 1 nhân và 4 nhân trùng đến 10 chữ số (nmax và nmean) → cài đặt bất biến phân hoạch.
- Φ vượt 1 (max 1,004–1,005) → kẹp trên bản sao trước khi đo góc như 12-Q; nứt thẳng ở cả 4 ca (như bài: nmax/nmean không ghi đè).
- Lệch có hệ thống nhỏ +0,1…+0,2 điểm (PFX hụt ít hơn bài một chút), cùng chiều với độ lệch +0,05…+0,09 điểm của chiếu L2 ở 12-Q.

## Phán quyết (theo tiêu chí ghi trước)
**Phát hiện 2 lặp lại trên mã ngoài: ĐẠT** — 4/4 ô cùng dấu, |e_pfx − e_bài| ≤ 0,20 điểm % (ngưỡng 1).
Kỳ vọng ghi trước (ĐẠT) đúng.

## Sự cố trong khi chạy (nói rõ)
- Ảnh `dolfinx/dolfinx:stable` chuyển sang **0.12.0 (PETSc 3.26)** ngày 11/12 giữa run đầu: hai ca nx400 khởi động trên ảnh
  mới, `pip install scifem` hỏng (thiếu ffcx khi build) và `mpirun -n 4` lỗi cấp phát → thoát ngay (log `chay/loi-anh-0.12_*`).
  Đã ghim `dolfinx/dolfinx:v0.11.0` trong workflow và chạy lại hai ca nx400 (run 48823900075). Hai ca nx200 chạy trên 0.11.0.post0.
  **Mọi workflow khác dùng `:stable` sẽ chạy trên 0.12.0 từ nay.**
- Lần commit của run chạy lại bị git nhận rename nên ghi log mới đè lên `loi-anh-0.12_*`; đã tách lại thủ công
  (`A_T_*_nx400.log` = log v0.11 thật; `loi-anh-0.12_*` = nội dung commit 7738573).

## Một câu đề xuất cho bài
Cài lại cực đại nút và trung bình nút (đúng định nghĩa của bài) vào PhaseFieldX 0.4.1, cùng khe hình học: tải đỉnh thấp hơn
DG0 16,7 % / 13,7 % (cực đại) và 6,8 % / 5,2 % (trung bình) ở h = ℓ/2 / ℓ/4, trùng số của bài trong 0,2 điểm %.
