# Vòng 12-M — kết quả (11/12/2026)

Ghi trước: `GHI-TRUOC.md` (không đổi). Khe hình học nx200, 1 nhân, args KB_*_geo_n1. F_max bằng `code/tai_khoi_nut.py`,
θ 6ℓ bằng `code/measure_kink.py` (dòng Λ = 0,06). Mọi ca qua đỉnh, tự dừng khi tải < 25 % đỉnh, EXIT=0, 1 chặng.
Tệp: `A_*.log`, `loaddisp_*.txt`, `goc_*.txt` (chép từ `ket-qua/2026-11-24-vong11-D`, nơi workflow ghi), `hoi-quy/`.

## (a) N2 — không lịch sử (H := ψ0+ hiện tại, giữ d ≥ d_cũ), cờ `--khong-lich-su`

| ca | F_max (N/mm) | e so DG0 cùng cờ | e cũ (có max thời gian) | Δe (điểm %) | θ 6ℓ | phán quyết |
|---|---|---|---|---|---|---|
| M12A_NH_dg0 | 768,55 | — | — | — | 0,01° | (DG0 dịch +0,06 % so 768,10) |
| M12A_NH_cg1nmax | 638,38 | −16,94 % | −16,88 % | −0,06 | −0,00° | **max thời gian không góp** |
| M12A_NH_cg1nmean | 714,25 | −7,07 % | −7,03 % | −0,04 | 0,00° | **max thời gian không góp** |

Bỏ max theo thời gian đổi F_max dưới 0,07 % ở cả ba sơ đồ; độ hụt của cực đại nút và trung bình nút giữ nguyên tới
0,06 điểm %. Độ hụt do điểm đánh giá không gian của ψ0+, không do max theo thời gian khuếch đại. (Dưới kéo đơn điệu,
ψ0+ tại mỗi điểm lưu tăng đơn điệu đến đỉnh, nên max theo thời gian gần như không hoạt động trước đỉnh — chính vì vậy
nó không thể là nguồn của độ hụt.)

Hồi quy cờ: main cũ vs nhánh `vong12-M-khong-lich-su`, 40 bước, dg0 + cg1nmax: TRÙNG TỪNG BYTE (loaddisp, H-INVARIANT);
khói `--khong-lich-su` EXIT=0 (`hoi-quy/ket-luan.txt`). Gộp main chỉ thêm 8 dòng.

## (b) N3 — staggered một lượt/bước (`--maxstagg 1 --maxbad 100000`)

| ca | F_max (N/mm) | e so DG0 cùng sơ đồ | e cũ (lặp đến hội tụ) | Δe (điểm %) | θ 6ℓ | phán quyết |
|---|---|---|---|---|---|---|
| M12B_S1_dg0 | 783,03 | — | — | — | 0,19° | (DG0 dịch +1,94 % so 768,10) |
| M12B_S1_cg1nmax | 655,51 | −16,28 % | −16,88 % | +0,60 | −0,07° | **giữ cả dấu lẫn độ lớn** |

Staggered một lượt nâng tải mọi sơ đồ (~+2 %, sai số trễ đã biết của sơ đồ một lượt), nhưng độ hụt tương đối của cực đại
nút giữ −16,3 % (lệch 0,6 điểm % so lặp đến hội tụ).

## Đề xuất cho bài (một câu)
Độ hụt tải của cực đại nút (−16,9 %) và trung bình nút (−7,1 %) giữ nguyên tới 0,1 điểm % khi bỏ max theo thời gian
(chỉ giữ ràng buộc d ≥ d_cũ) và tới 0,6 điểm % khi chuyển sang staggered một lượt/bước, nên nó là hệ quả của điểm đánh giá
không gian của ψ0+, không phải của cơ chế lịch sử hay của sơ đồ lặp.
