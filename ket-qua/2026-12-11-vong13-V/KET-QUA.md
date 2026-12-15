# Vòng 13-V — kết quả (15/12/2026)

Ghi trước: `GHI-TRUOC.md` (ca, đo, phán quyết không đổi; mục "Theo dõi" ghi việc ghim ảnh DOLFINx 0.11.0.post0 sau khi
`stable` lên 0.12 và chạy lại 15 ca). Mọi ca dưới đây chạy trên DOLFINx 0.11.0.post0 / PETSc 3.25.1 (dòng `DOLFINx` trong log),
EXIT=0, qua đỉnh, tự dừng khi tải < 25 % đỉnh. Tệp: `chay/A_*.log`, `chay/loaddisp_*.txt`, `chay/goc_*.txt` (lát giữa, `_z0`, `_zt`).
Run: 48766743801 (huỷ, chỉ V2_cg1_nx100_n1, V2_cg1_nx200_n4 dùng được), 48806356993, 48908996451.
F_max = cực đại |F| (`tai_khoi_nut.py`), 3D: N/mm = phản lực / t. θ = "goc TB" dòng Λ = 6ℓ của `measure_kink.py`.

## Phán quyết
- **Phát hiện 1: LẶP LẠI** trên cả hai lưới 3D. cg1 (ghi đè, 4 nhân MPI) nghiêng −47,28° (nx100 nz2) và −38,26° (nx200 nz1),
  DG0-3D 0,01° ở cả hai.
- **Phát hiện 2: LẶP LẠI** trên cả hai lưới. e_3D(cg1nmax) = −18,67 % (nx100) / −16,88 % (nx200), cùng dấu, |e_3D − e_2D| = 0,00 điểm %.

## Bảng chính (3D biến dạng phẳng u_z = 0 hai mặt z, khe hình học, amor3d)
| lưới | sơ đồ | F_max 3D | e_3D | θ 6ℓ 3D (giữa / z0 / zt) | F_max 2D | e_2D | θ 2D |
|---|---|---|---|---|---|---|---|
| nx100 nz2 | dg0 | 838,3230 | — | 0,01° (cả 3) | 838,3230 | — | 0,01° |
| | cg1nmax | 681,7707 | −18,67 % | 0,00° | 681,7707 | −18,67 % | 0,00° |
| | cg1nmean | 771,6406 | −7,95 % | 0,01° | 771,6406 | −7,95 % | 0,01° |
| | cg1 (4 nhân) | 779,0212 | −7,07 % | **−47,28°** (cả 3) | 761,19 (n4) / 821,15 (n1) | −9,20 / −2,05 % | −50,92° / −46,57° |
| nx200 nz1 | dg0 | 768,0931 | — | 0,01° | 768,0931 (KP, 12-P) | — | — |
| | cg1nmax | 638,4156 | −16,88 % | 0,00° | 638,4156 (KP) | −16,88 % | — |
| | cg1nmean | 714,0288 | −7,04 % | −0,02° | 714,0288 (KP) | −7,04 % | — |
| | cg1 (4 nhân) | 718,2576 | −6,49 % | **−38,26°** (cả 3) | 669,67 (n4) / 739,38 (n1) | −12,81 / −3,74 % | −41,20° / −37,83° |

Kèm:
- F_dg0,3D / F_dg0,2D − 1 = 0 (trùng mọi chữ số in ra) ở cả hai lưới; cg1nmax, cg1nmean cũng trùng 2D tới 4 chữ số thập phân →
  đúng kỳ vọng ghi trước: lưới đùn + u_z = 0 cho đúng bài toán 2D với sơ đồ không phụ thuộc thứ tự, nên Phát hiện 2 lặp lại
  là hệ quả đồng nhất thức, không phải bằng chứng độc lập về 3D.
- cg1 (ghi đè) là phép thử có thông tin: thứ tự ghi 3D (nút lát giữa có 8 phần tử kề ở nz2) và phân hoạch MPI khác 2D, F_max
  khác mọi bản 2D (n1, n4), nhưng hướng nứt vẫn nghiêng −38…−47°, cùng chiều và cùng cỡ với 2D (−37,8…−50,9°). Nứt nghiêng
  giống hệt trên lát z = 0, giữa, z = t (thứ tự ghi không tạo biến thiên theo z ở đây). e của cg1 phụ thuộc số nhân (2D: −2,0 vs −9,2 %
  nx100; −3,7 vs −12,8 % nx200) — tải của sơ đồ ghi đè không dùng được làm số so sánh.

## Ca mặt tự do (kèm, không vào phán quyết) — nx100 nz2, t = 0,02 = 2ℓ, mặt z tự do
| sơ đồ | F_max (N/mm) | e | θ 6ℓ (giữa / z0 / zt) |
|---|---|---|---|
| dg0 | 791,3440 | — | 0,02° |
| cg1nmax | 647,0609 | −18,23 % | 0,01° |
F_dg0,free / F_dg0,faces − 1 = −5,60 % (tấm mỏng gần ứng suất phẳng). e_free − e_faces = +0,44 điểm % → độ hụt của cực đại nút
giữ dấu và độ lớn khi bỏ ràng buộc biến dạng phẳng; nứt thẳng.

## Ghi chú chi phí
3D 4 nhân: dg0 nx100 nz2 ≈ 4,9 h, nx200 nz1 ≈ 5,1 h; cg1 nx200 nz1 cần 3 chặng (~14 h). 2D tương ứng 15–60 phút 1 nhân.
Không viết vào bản thảo.

## Đề xuất cho bài (một câu)
Trên lưới hex 3D (khe hình học đùn, biến dạng phẳng, 4 nhân MPI) nội suy nút ghi đè vẫn làm nứt nghiêng −38…−47° trong khi DG0
thẳng, còn độ hụt tải của cực đại nút (−18,7 / −16,9 %) trùng 2D tới mọi chữ số và giữ trong 0,5 điểm % khi mặt z tự do.
