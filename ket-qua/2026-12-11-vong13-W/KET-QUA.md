# Vòng 13-W — kết quả hồi quy gộp mọi cờ trên HEAD main

Tiêu chí, danh sách ca: `GHI-TRUOC.md`, `ca.txt`. Bảng gốc từng ca: `lan-N/nhom-*/bang.tsv` (cột: ca, số nhân, kết quả,
căn cứ, thời gian). `luu:<tệp>` = trùng từng byte (loaddisp + H-INVARIANT) với tham chiếu đã lưu đó; `may:<commit>` =
không trùng tham chiếu lưu nào (máy runner khác họ làm tròn), nhưng trùng từng byte với mã `<commit>` chạy lại trên
cùng máy. Không ghi đè thư mục kết quả cũ nào.

## Lượt 1 — HEAD 69522dc (benchmark_A.py = ea46ad8), run 48762787930, 3 job

| Nhóm | Máy | Ca | ĐẠT | trùng tham chiếu lưu | trùng ref cùng máy |
|---|---|---|---|---|---|
| a b c | AMD EPYC 9V74 | 32 | 32 | 22 | 10 (gồm MD_khong_co: không có tham chiếu lưu) |
| d | AMD EPYC 7763 | 8 | 8 | 7 | 1 (K_ft) |
| e f | AMD EPYC 7763 | 18 | 18 | 6 | 12 |
| **Tổng** | | **58** | **58** | 35 | 23 |

Không ca nào KHÔNG ĐẠT → không cần bisect/sửa. `py_compile` 28/28 tệp `code/*.py` OK trên runner.

Ghi chú trung thực:
- K_ft (600 bước, 4,8 giờ gồm cả chạy ref): ref_commit ea46ad8 chính là bản benchmark_A.py của HEAD lượt 1, nên
  nhánh "trùng ref cùng máy" ở ca này chỉ chứng tỏ tất định trên cùng máy, không phải so với mã cũ; không trùng 2
  tham chiếu lưu (lưu chạy trên máy Intel/AMD khác). Các ca E_* (cùng tính năng --ft, 20 bước) trùng tham chiếu lưu.
- Ca MD_khong_co (không cờ: WU ell 0.02, 60 bước) mất ~1 giờ mỗi lần chạy; HEAD trùng 0261b8b (09/12) từng byte.
- "Rà mã": 45 cờ argparse, không trùng dest, không `args.X` nào thiếu khai báo; chỉ cặp tiền tố `--notch`/`--notchw`
  (argparse ưu tiên khớp đúng). Từng cờ mới (AT1, stagtol, refine-tip, khong-lich-su, amor3d, round, surfing, tri,
  jitter, udeg, ft, xtip, dg1nut, dmaxit, maxstagg, phanhoach) đều có ca khói chạy trên HEAD và trùng byte ⇒ không cờ
  nào bị gộp xoá/đè.

**Ảnh container (bổ sung 11/12 22:00).** `dolfinx/dolfinx:stable` chuyển sang v0.12.0 lúc ~12:56–13:04 UTC ngày 11/12
(Docker Hub). Lượt 1 kéo ảnh lúc 10:28–10:48 UTC: log cả 3 job ghi `Digest: sha256:2ae4bfbc0d90…` = **v0.11.0**
(không phải 0.12) — khớp việc 35 ca trùng từng byte với tham chiếu lưu (0.11). Từ ebf0d9c main ghim mọi workflow,
gồm `hoi-quy-vong13W.yml`, về `dolfinx/dolfinx:v0.11.0`; lượt 2 chạy trên ảnh ghim này.

## Lượt 2 — HEAD b05d2b0 (~12 giờ sau), run 48888964459, ảnh ghim `dolfinx/dolfinx:v0.11.0`

So với lượt 1, benchmark_A.py có thêm 3 commit của phiên khác: 8cc2a25/04c964b (`--bo-giai monolithic`, 13-U) và
076814a (`--duong-tai`, 13-S). Thêm 4 ca nhóm g: B_dg0_13S, B_cg1nmax_13S (so với tham chiếu của 13-S/13-U),
K_duong_tai (13-S không lưu loaddisp khói → chỉ so với ref 076814a trên cùng máy), K_mono (so HU_mono_khoi).

| Nhóm | Máy | Ca | ĐẠT | trùng tham chiếu lưu | trùng ref cùng máy |
|---|---|---|---|---|---|
| a b c | AMD EPYC 9V74 | 32 | 32 | 22 | 10 |
| d | AMD EPYC 7763 | 8 | 8 | 7 | 1 (K_ft) |
| e f g | Intel Xeon 6975P-C | 22 | 22 | 14 | 8 |
| **Tổng** | | **62** | **62** | 43 | 19 |

`py_compile` 31/31 tệp `code/*.py` OK. Không ca nào KHÔNG ĐẠT ở cả hai lượt → không cần bisect, không sửa mã.

## Kết luận

Cả hai lượt (HEAD 69522dc và b05d2b0): **mọi phép hồi quy của các workflow `hoi-quy-*.yml` + ca mặc định không cờ
đều trùng từng byte** (58/58 và 62/62). Mọi cờ đã gộp (AT1, stagtol, refine-tip, khong-lich-su, maxstagg, amor3d,
notch geom/round/hang-nut, surfing, cell tri, jitter, udeg, ft, xtip, dg1nut, dmaxit, phanhoach, duong-tai,
bo-giai monolithic) cùng tồn tại trên main mà không đè nhau; đường mặc định không đổi. Giới hạn: ca K_ft chỉ so tất
định cùng máy (xem ghi chú lượt 1); stag-omega (13-U) chưa có trên main nên không kiểm.
