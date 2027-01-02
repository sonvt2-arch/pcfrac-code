# Phần C: kết quả (DOLFINx 0.11.0, mã pcfrac 7f1011d)

Dùng khoảng 18/20 giờ máy. Lựa chọn khi chạy: `GHI_CHU.md`. Số: `ket_qua/*.csv`.

## Đạt / trượt
| Tiêu chí | Kết quả |
|---|---|
| C0 hồi quy SENT (≤ 0,05 %) | **Đạt**: DG0 768,097; cực đại nút 638,442 N/mm |
| C1 L2 trong surfing (≤ 3 % mọi lưới) | **Trượt** (h/ℓ = 1/2 lệch 15,4 %) |
| C2 tách lưới khỏi phân hoạch | **Không kết luận đủ**: nghiêng ở 1/2 và 1/4; 1/8 chưa tới đỉnh |
| C3 nguyên nhân A_H đổi dấu | **Chưa xác định** |

## C1: trung bình J/G_c,eff, bước 61–80
| Lưu | h/ℓ = 1/2 | 1/4 | 1/8 |
|---|---|---|---|
| L2 | 1,154 | 0,975 | không có số |
| DG0 (đối chứng) | 0,972 (Bảng S24: 0,972, khớp) | không chạy | không chạy |

## C2: khe hình học, ℓ = 0,02 mm, một tiến trình, góc cửa sổ 6ℓ
| h/ℓ | θ ghi đè | θ DG0 | F_max ghi đè / DG0 (N/mm) | e |
|---|---|---|---|---|
| 1/2 | −42,9° (chạm biên) | +0,2° | 689,7 / 714,6 | −3,5 % |
| 1/4 | −30,2° | +0,5° | 666,6 / 686,9 | −2,9 % |

|θ| giảm khi mịn lưới; chỉ có hai lưới. Góc ở 1/4 đo trên trường d chụp giữa chừng, khi vết đã qua cửa sổ đo.

## C3: ghi đè, 200×200, ℓ = 0,01
A_H bước 1 = +3,89e-3; đổi dấu ở bước 177 (khớp SI S17). Từ bước 1 đến 177, cột nút mũi góp 32 % mức đổi, các nút còn lại 68 %: không phần nào đạt 80 %. Giả thuyết sai: cột mũi âm ngay từ đầu (−1,02e-2), phần còn lại dương (+1,41e-2). Quan sát thêm: A_H trùng A_ψS (trường hiện tại đã lưu) tới 2e-7 ở bước 177, còn nghiệm chưa lưu chỉ có A_ψU = −1,3e-4.

## Câu đề nghị đưa vào bài
- "In the surfing test, the L2 projection gave J/G_c,eff = 1.154 at h/ℓ = 1/2 and 0.975 at h/ℓ = 1/4; it therefore misses the 3% criterion on the coarsest mesh."
- "On one process, the overwrite deflected the crack on the geometric slit by −42.9° at h/ℓ = 1/2 and −30.2° at h/ℓ = 1/4 (DG0: 0.2° and 0.5°), so the deflection does not require mesh partitioning."
- "At the sign change, A_H on the slit followed the asymmetry of the current stored field rather than of the solution; its origin was not identified."

## Giới hạn
- L2 ở 1/8 dừng ở bước 43/80; không chạy 1/16, quad, DG0 ở 1/4.
- Ghi đè và DG0 ở h/ℓ = 1/8 dừng trước đỉnh tải.
