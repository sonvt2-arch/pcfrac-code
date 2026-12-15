# Vòng 12-F — KẾT QUẢ: nx800 sạch, `--dmaxit 40` từ đầu

Ba ca nx800 chạy lại từ bước 0 với `--dmaxit 40` suốt (đúng điều kiện KM_dg0_geo_nx800_n4), tag `KL_`, không dùng điểm kiểm cũ.
Toàn bộ bước tính trên dolfinx v0.11.0 (sự cố ảnh 0.12 chỉ làm hỏng 2 chặng không tính bước nào, xem NHAT-KY.md).
Log, loaddisp, θ: `so-lieu/`.

| Ca | F_max sạch (N/mm) | bước đỉnh | e so DG0 716,74 | Phán quyết (2 %/5 %) | 11-D (trần đổi giữa chừng) | sạch − 11-D | θ 6ℓ (TB / sai số) |
|---|---|---|---|---|---|---|---|
| DG0 (KM_dg0) | 716,74 | 547 | — | — | — | — | 0,06° / 0,16° |
| quad | 707,41 | 539 | −1,30 % | KHỚP | 707,41 | 0,0000 | 0,07° / 0,12° |
| cg1l2 | 706,44 | 538 | −1,44 % | KHỚP | 706,44 | 0,0000 | 0,01° / 0,05° |
| cg1avg | 718,85 | 549 | +0,30 % | KHỚP | 718,85 | 0,0000 | 0,01° / 0,02° |

Đường F–u sạch và 11-D trùng tới bước đỉnh: |ΔF| < 4·10⁻⁵ N/mm trên mọi bước, chênh đầu tiên > 10⁻⁶ chỉ xuất hiện ở bước đỉnh/sau đỉnh;
F_max trùng tới 4 chữ số thập phân (707,4077 / 706,4381 / 718,8537). Trần vòng 200 của 11-D không bao giờ có hiệu lực trước đỉnh.

## Phán quyết (theo GHI-TRUOC)
Cả ba KHỚP → quad/cg1l2/cg1avg khớp DG0 ở nx800 với điều kiện sạch; kết luận 11-D giữ nguyên, số 11-D là số sạch.

## Đề xuất cho bài
Ở nx800, lưu H theo điểm cầu phương, chiếu L² lên CG1 hay trung bình nút đều cho F_max trong 1,5 % của DG0 (−1,30/−1,44/+0,30 %) và θ ≈ 0°, nên sai lệch lớn của cực đại nút là do toán tử lấy cực đại chứ không do không gian lưu H.
