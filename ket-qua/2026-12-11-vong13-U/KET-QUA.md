# Vòng 13-U — kết quả (12/12/2026)

Ghi trước: `GHI-TRUOC.md` (nội dung gốc không đổi; mục "Theo dõi" ghi ảnh ghim và việc kích hoạt dự phòng stag-omega).
SENT khe hình học, AT2, nx200, 1 nhân, args KB_*_geo_n1 (bỏ `--do-B`). Ảnh DOLFINx 0.11.0.post0 ghim digest.
F_max bằng `code/tai_khoi_nut.py` (`tai_*.txt`), θ 6ℓ bằng `code/measure_kink.py` (`goc_*.txt`, dòng Λ = 0,06).
Mọi ca EXIT=0, qua đỉnh, tự dừng khi tải < 25 % đỉnh. Workflow `.github/workflows/vong13-U.yml`; run 48762676170
(hồi quy 1 + cg1nmean monolithic), 48824567197 (4 ca chạy lại sau sự cố ảnh), 48876070983 (hồi quy 2 + 4 ca stag-omega).

## Phán quyết (họ stag-omega, theo quy tắc dự phòng đã ghi trước): **BỀN**

| S | e staggered (cũ) | e stag-omega (ω = 1,5) | Δe (điểm %) | e monolithic (báo kèm) | Δe mo | phán quyết |
|---|---|---|---|---|---|---|
| cg1nmax (chính) | −16,881 % | **−16,886 %** | −0,005 | −16,882 % | −0,001 | **bền** |
| cg1nmean | −7,033 % | −7,028 % | +0,005 | −7,028 % | +0,005 | bền |
| cg1l2 | −3,915 % (U13_ST, vòng này) | −3,910 % | +0,005 | −3,910 % | +0,005 | bền |

F_max (N/mm): DG0 staggered 768,10 / stag-omega 768,084 / monolithic 768,081; cg1nmax 638,44 / 638,387 / 638,414;
cg1nmean 714,08 / 714,103 / 714,102; cg1l2 738,028 (U13_ST) / 738,053 / 738,052. DG0 dịch −0,002 % ở cả hai bộ giải mới.
Dấu e giữ ở cả ba S, |Δe| ≤ 0,005 điểm % (ngưỡng bền 1 điểm %). Độ hụt của cực đại nút không gắn với bộ giải staggered.

θ 6ℓ (báo kèm): mọi ca |θ| ≤ 0,02°, trừ U13_OM_cg1l2 0,29° (vẫn thẳng; khác biệt hậu đỉnh, không vào phán quyết).

## Monolithic — vì sao chỉ báo kèm
`--bo-giai monolithic`: Newton đồng thời (u, d), `vinewtonrsls` d_n ≤ d ≤ 1, LU MUMPS, H = max(H_n, Π_S ψ0+(u_k)) tính lại
ở mỗi lần tính phần dư (cùng bài toán rời rạc), Jacobian không chứa ∂H/∂u (Newton không chính xác), ≤ 100 vòng.
- Hội tụ tốt trên nhánh đàn hồi và phần lớn nhánh hư hỏng ổn định; hết 100 vòng (SNES=−5) khi gần đỉnh, nơi độ cứng tiếp
  tuyến suy biến và khối ∂H/∂u bị bỏ đi trở nên quan trọng.
- Bước cứu bằng staggered: dg0 584–596 (**trong** cửa sổ đỉnh, đỉnh 594); cg1nmax 483–487 (**gồm** bước đỉnh 483);
  cg1nmean 549–556 và cg1l2 568–576 (chỉ sau đỉnh 547 / 567, khi tải đã < 0,95 F_max).
- Theo quy tắc ghi trước, dg0 và cg1nmax không tính "monolithic qua đỉnh" → kích hoạt staggered có gia tốc. Dù vậy F_max
  monolithic khớp staggered tới 0,03 N/mm ở cả bốn S (bảng trên).

## Stag-omega
`--bo-giai stag-omega --omega 1.5`: d_{k+1} = clip(d_k + ω(d̃ − d_k), d_n, 1), d̃ giải với cận dưới d_n (cho phép kéo lại phần
vượt), H = max(H_n, Π_S ψ0+(u_k)) (không khoá max qua các vòng); cùng tiêu chí thoát max|Δg| < 1e-6, trần 200.
Số vòng tại đỉnh: dg0 165, cg1nmean 88, cg1l2 133 (hội tụ); cg1nmax bước 483 chạm trần 200 (bước bắt đầu nhảy vết nứt,
như staggered thường), bước 482 hội tụ ở 85 vòng với F = 638,33 — dùng 482 thì e = −16,894 %, phán quyết không đổi.

## Hồi quy mã (`hoi-quy/ket-luan.txt`)
Cả hai lần (sau `monolithic`, sau `stag-omega`): main cũ vs nhánh, 40 bước, dg0 + cg1nmax — TRÙNG TỪNG BYTE (loaddisp,
H-INVARIANT); khói 10 bước EXIT=0. Gộp main: 04c964b (+98 dòng), b166267 (+31 dòng, sửa 1 dòng `choices` của chính cờ này).

## Giới hạn
- nx400 không chạy (chi phí LU × 800 bước vượt một chặng 6 giờ; workflow không có chặng nối).
- Sự cố: thẻ `dolfinx:stable` lên 0.12 giữa run đầu → 4 ca EXIT=1 lúc dựng lưới; chạy lại trên digest 0.11.0.post0.

## Đề xuất cho bài (một câu)
Độ hụt tải của cực đại nút (−16,9 %), trung bình nút (−7,0 %) và chiếu L² (−3,9 %) so với DG0 giữ nguyên tới 0,005 điểm %
khi thay staggered bằng staggered có gia tốc (ω = 1,5) hoặc Newton đồng thời (u, d), nên kết luận về nơi lưu H không phụ thuộc
bộ giải.
