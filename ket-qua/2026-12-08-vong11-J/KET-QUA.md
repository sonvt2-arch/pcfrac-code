# KẾT QUẢ — vòng 11-J (hậu xử lý, không mô phỏng mới)

Tiêu chí: GHI-TRUOC.md (commit 5329a0d, trước khi tính). Script: `code/vong11J.py` (có assert tự kiểm: Spearman, K0/u_kp trên đường cong giải tích, cận W, u/F khớp giữa B_*_buoc.txt và loaddisp). Bảng thô đầy đủ: `bang.md`.

**Thiếu dữ liệu (nói rõ):** điểm kiểm chỉ lưu 2 bước cuối (sau vỡ) và không có lần chạy khe hình học nx200/nx400 nào → **không có ∫H dΩ toàn miền và diện tích {d>0,5} tại bước trước đỉnh**. Dùng thay thế đã ghi trước: I_H = ∫H trên hộp R (4ℓ trước đầu khe), ΔΓ, d_max. Ghi chú: tại bước quyết định d_max ≤ 0,073 ở mọi sơ đồ/lưới, nên vùng {d>0,5} (khe hình học, không có d=1 áp đặt) vốn bằng 0 trước đỉnh — đại lượng đó sẽ không phân biệt được sơ đồ dù có trường.

## #1 Cơ chế tải — **KHỚP** (theo ngưỡng ghi trước)
- Quy tắc an toàn kích hoạt: cực đại nút đạt đỉnh (u = 4,83e-3 / 4,76e-3) trước u_ref (0,9 F_max DG0 = 5,20e-3 / 4,94e-3), nên bước quyết định là u = 0,9·min u_đỉnh = **4,347e-3 (nx200), 4,284e-3 (nx400)** — trước đỉnh của cả 7 sơ đồ.
- ρ(−I_H, F_max), n = 7: **+0,893 (nx200; 4/7 cùng hạng), +0,964 (nx400; 5/7)** → cả hai ≥ 0,8.
- Hạng 1 và 2 đầu/cuối khớp ở cả hai lưới: cực đại nút có I_H lớn nhất (gấp 1,46 / 1,30 lần DG0) và F_max thấp nhất; TB diện tích (cg1avg) I_H nhỏ nhất, F_max cao nhất; DG0 thứ 6/6, quad 5/5. Hoán đổi chỉ ở nhóm giữa (ghi đè cg1, TB nút, L2).
- Phụ (không quyết): ρ(−ΔΓ, F_max) = +0,893 / +0,964; ρ(−d_max, F_max) = +0,857 / +0,929 — cùng chiều.
- Giới hạn: n = 7 (ngưỡng một phía α 0,05 ≈ 0,714); hai lưới không độc lập; I_H là ∫ trên hộp 4ℓ, không phải toàn miền; cùng dữ liệu với phân tích 0,8·u (phan-tich-H, 6 sơ đồ, đã "lẫn" ở nx200 vì ngưỡng 0,886 chặt hơn) — kết quả ổn định khi thêm quad và đổi bước, nhưng không phải xác nhận độc lập. Đây là tương quan thứ tự, chưa phải chứng minh nhân quả.

## #14 Chỉ số ngoài F_max
- **Độ cứng trước đỉnh K0**: 141 284 (nx200), 141 161 N/mm² (nx400); các sơ đồ lệch DG0 ≤ **+0,09 %** (cực đại nút lớn nhất) — đúng kỳ vọng ghi trước (< 1 %): phần đàn hồi không phân biệt sơ đồ.
- **u khởi phát (δ 0,10): không xác định ở mọi sơ đồ** — đường cong gần tuyến tính tới đỉnh, δ tại đỉnh chỉ 0,059–0,085 (AT2 không ngưỡng, vỡ giòn 1–2 bước). ρ_kp không tính được. Nếu bài muốn chỉ số này phải hạ ngưỡng δ (vd 0,05) — đó sẽ là tiêu chí mới, cần ghi trước lại.
- **Năng lượng**: W_d/(Gc·ΔΓ_cuối) = 0,61–1,10 (nx200), 0,77–1,18 (nx400); Gc = 2,7 N/mm. DG0 1,10 / 1,18 và quad 1,04 / 1,06 gần 1; ghi đè/L2/cực đại nút 0,61–0,80. Không dùng làm chỉ số so sánh được: các lần chạy dừng ở giai đoạn khác nhau (F_cuối/F_max 0–0,23), ΔΓ_cuối 0,57–1,40 mm (đường nứt nghiêng dài hơn), và sụt tải 1–2 bước nên ∫F du qua bước sụt chỉ ước lượng (cận dưới/trên lệch ±0,3 %, nhưng đường đi thật trong bước không biết).

## Câu cho bài (tiếng Anh, US)
At a common load step taken before the peak of every scheme (0.9 of the earliest peak displacement), the history field integrated over a 4ℓ box ahead of the notch tip ranks the seven storage schemes in nearly the reverse order of their peak loads (Spearman ρ = 0.89 and 0.96 at h/ℓ = 0.5 and 0.25, n = 7), with the nodal-maximum scheme storing 30–46 % more than DG0 and having the lowest peak load. This is consistent with, but does not prove, the proposed mechanism. The pre-peak elastic stiffness differs by less than 0.1 % among the schemes, and the load–displacement curves stay within 10 % of linear up to the peak, so neither stiffness nor onset displacement discriminates between them.

XONG
