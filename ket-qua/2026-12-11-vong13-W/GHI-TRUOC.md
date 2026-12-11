# Vòng 13-W — ghi trước (11/12/2026, trước khi chạy)

**Mục đích.** Nhiều phiên đã gộp cờ vào `code/benchmark_A.py` (AT1, stagtol, refine-tip, khong-lich-su, maxstagg,
amor3d, notch round/geom, surfing, tri-geom, jitter, udeg, ft, xtip, dg1nut, dmaxit, phanhoach…), mỗi phiên hồi quy
trên main của lúc đó; từng có sự cố gộp xoá nhầm `--refine-tip` (khôi phục ad92f33). Vòng này chạy lại **mọi** phép
hồi quy của 21 tệp `.github/workflows/hoi-quy-*.yml` trên **HEAD main hiện tại**, cộng một ca mặc định không cờ.

**Cách làm (gộp để đỡ tắc hàng đợi).** Không chạy lại 21 workflow cũ nguyên dạng: chúng so main với nhánh tính năng
(nhiều nhánh đã gộp/xoá) và ghi đè thư mục kết quả cũ. Thay vào đó MỘT workflow `hoi-quy-vong13W.yml` (3 job song
song) chạy `code/hoi_quy_vong13W.sh` trên danh sách `ca.txt` = 58 ca: lệnh "moi"/"khoi" của từng workflow cũ
(đã khử trùng: các lệnh y hệt ở nhiều workflow gộp thành một ca, so với mọi tham chiếu đã lưu của lệnh đó).
Kết quả ghi vào `lan-1/`, `lan-2/` (thư mục mới; không đụng kết quả các run đã xong).

| Nhóm | Ca | Nguồn workflow |
|---|---|---|
| a | MD_khong_co (không cờ nào); B_dg0/cg1nmax/cg1nmean/quad (SENT AT2 nx200 40 bước --notch geom); B_WU_dg0; B_tri_dg0; B_hangnut_dg0/cg1; N_dg0/cg1 (không --notch) | stagtol, khong-lich-su, amor3d, 12L, at1, udeg, surfing, tinh, tri-geom, round, xtip, dg1nut, dmaxit, notch, phan-hoach, maxstagg |
| b | N_*_n2, N_cg1_phmd, N_dg0_ms200, B_*_dmaxit40, W_cg1, W_md, W_md_ms200 (WU ell0.05 spectral) | phan-hoach, maxstagg, dmaxit, cell, jitter, hspace, vong3 |
| c | E_* (6 ca ft), K_stagtol, K_khong_lich_su, K_amor3d, K_dg1nut, K_jitter_n1/n2 | ft, stagtol, khong-lich-su, amor3d, dg1nut, 12L |
| d | K_ft (600 bước), K_AT1_* (n2), K_round_* | ft, at1, round |
| e | K_surf_n1/n2, T_* (refine-tip, nx400) | surfing, tinh |
| f | K_trigeo_* (n2), K_u2_*, K_xtip_n1/n2 | tri-geom, udeg, xtip |

Không đưa vào (không có loaddisp tham chiếu lưu hoặc là phép thử chức năng, không phải hồi quy byte): chạy-tiếp
`--ckpt/--resume` (hspace, vong3, notch/thu), `thu_at1_nguong.py`, `chan_doan_ghi_sau.py`, bảng phân hoạch
`phan-hoach/thu`, `HC_dg0_200` (dmaxit 200 — chỉ có log), `HG_xtip_khoi_n1_0af5371` (mã cũ cố định).

**Tiêu chí (cố định trước).** Mỗi ca ĐẠT khi HEAD thoát 0 và:
1. `loaddisp` trùng **từng byte** với ít nhất một tham chiếu đã lưu cùng lệnh, cùng số nhân, **và** các dòng
   `H-INVARIANT` trong log trùng từng byte với log của tham chiếu đó (nếu log tham chiếu không có dòng này — mã cũ —
   chỉ so loaddisp, ghi chú `ref-khong-co-H-INV`); hoặc
2. nếu không trùng tham chiếu nào: chạy lại mã `ref_commit` của ca (cột 4 `ca.txt`, commit main đã gộp tính năng đó,
   hoặc 0261b8b cho ca nền) **trên cùng máy** và HEAD trùng từng byte với nó (loaddisp + H-INVARIANT).
   Lý do có nhánh 2: tham chiếu đã lưu cho cùng một lệnh vốn có hai họ md5 khác ở chữ số cuối (vd. B_dg0: 0d7d2ae5 vs
   5323e504, khác ở ~1e-16 tương đối) do máy runner khác nhau — trùng byte chỉ có nghĩa trên cùng máy.
   Ca MD_khong_co không có tham chiếu lưu → chỉ dùng nhánh 2.

Ngược lại KHÔNG ĐẠT → `git bisect` trên lịch sử main của `code/benchmark_A.py` (giữa ref_commit và HEAD) với chính
lệnh của ca, sửa tối thiểu, hồi quy lại. Lượt 2: ~12 giờ sau, trên HEAD main mới, cùng danh sách và tiêu chí.

**Rà mã tĩnh (làm trước, máy cục bộ, HEAD 7 commit eb35b9c, benchmark_A.py = ea46ad8):** `py_compile` mọi `code/*.py`
OK; 45 cờ argparse, không trùng `dest`; mọi `args.X` dùng đều được khai báo (`--plane` đọc qua `getattr`); cặp tiền tố
duy nhất `--notch`/`--notchw` (argparse ưu tiên khớp đúng, không đè). Workflow chạy lại `py_compile` trên runner.
