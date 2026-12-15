# Vòng 13-W2 — kết quả hồi quy cuối trên HEAD main

Tiêu chí, danh sách: `GHI-TRUOC.md`, `ca.txt` (63 ca). Bảng gốc: `lan-1/nhom-*/bang.tsv`. `luu:<tệp>` = trùng từng byte
(loaddisp + H-INVARIANT) với tham chiếu đã lưu; `may:<commit>` = không trùng tham chiếu lưu nào nhưng trùng từng byte với
mã `<commit>` chạy lại trên cùng máy. Không ghi đè kết quả cũ nào.

## Lượt 1 — HEAD 70f3f705 (benchmark_A.py = 77463cce), run 49458355345, ảnh `dolfinx/dolfinx:v0.11.0`

| Nhóm | Máy | Ca | ĐẠT | trùng tham chiếu lưu | trùng ref cùng máy |
|---|---|---|---|---|---|
| a b c | AMD EPYC 9V45 | 32 | 32 | 22 | 10 (gồm MD_khong_co: không có tham chiếu lưu) |
| d | Intel Xeon Platinum 8573C | 8 | 8 | 5 (gồm K_ft) | 3 (K_AT1_*) |
| e f g | AMD EPYC 9V74 | 23 | 23 | 14 | 9 (gồm K_omega, K_duong_tai) |
| **Tổng** | | **63** | **63** | 41 | 22 |

`py_compile` 31/31 tệp `code/*.py` OK trên runner; rà tĩnh cục bộ: 48 cờ argparse, không trùng `dest`/tuỳ chọn, mọi
`args.X` đều có khai báo. Không ca nào KHÔNG ĐẠT → không bisect, không sửa mã.

Lượt 2 không cần: lúc kiểm (15/12 ~07:55 UTC, sau khi run xong) `git log 77463cce..origin/main -- code/benchmark_A.py`
rỗng — benchmark_A.py trên main không đổi trong lúc chạy.

Ghi chú:
- K_ft (600 bước, 2,3 giờ) lần này **trùng tham chiếu lưu** của 12-E (`hoi-quy-1/loaddisp_HE_khoi_ft.txt`), không chỉ
  tất định cùng máy như ở 13-W.
- K_omega (ca mới, stag-omega): ref 77463cce là chính bản HEAD → nhánh `may:` chỉ chứng tỏ tất định. So tay thêm với
  log khói 13-U `2026-12-11-vong13-U/hoi-quy/A_HU_omega_khoi.log`: dòng BO GIAI, PEAK LOAD 14.1779 N/mm, final load,
  u dừng trùng hệt; cả log chỉ khác đúng một chữ số cuối của `max` ở `H-INVARIANT step1` (…498e-03 vs …497e-03, ~1e-12
  tương đối) — cùng kiểu lệch họ làm tròn giữa máy runner đã thấy ở 13-W.
- MD_khong_co (không cờ, 95 phút): HEAD trùng 0261b8b từng byte → đường mặc định không đổi.

## Kết luận

Trên HEAD 70f3f705, **63/63 phép ĐẠT**: mọi phép hồi quy của các `hoi-quy-*.yml` (không có workflow mới sau b05d2b0),
ca khói stag-omega và ca mặc định không cờ đều trùng từng byte. Mọi cờ đã gộp (stag-omega, refine-tip/levels, ft,
notch round/geom/hang-nut, cell tri, duong-tai, udeg 2, amor3d, surfing, bo-giai monolithic, AT1, stagtol,
khong-lich-su, maxstagg, jitter, xtip, dg1nut, dmaxit, phanhoach) cùng tồn tại mà không đè nhau.
