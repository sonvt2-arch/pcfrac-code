# Vòng 13-W2 — ghi trước (15/12/2026, trước khi chạy)

**Mục đích.** Hồi quy cuối trên HEAD main hiện tại sau 13-W lượt 2 (HEAD b05d2b0). Kiểm lại toàn bộ cờ đã gộp vào
`code/benchmark_A.py` (stag-omega 13-U, refine-tip/refine-levels 12-A, ft 12-E, notch round 12-B — có sự cố ghi đè
đã khôi phục, cell tri 12-D — có sự cố xoá cờ đã sửa e6cf36f, duong-tai, udeg 2, split amor3d, load surfing, cùng mọi
cờ cũ) và đường mặc định không cờ.

**Rà lịch sử (HEAD f327c20).** Từ b05d2b0 đến HEAD (185 commit), `code/benchmark_A.py` chỉ đổi đúng một commit:
77463cce (`--bo-giai stag-omega`, `--omega`). Các cờ refine-tip, ft, round, tri, duong-tai, udeg, amor3d, surfing đã có
trước b05d2b0 và đã có ca trong 13-W. Không có tệp `.github/workflows/hoi-quy-*.yml` nào được thêm/sửa sau b05d2b0
→ lệnh khói/mới bổ sung duy nhất: ca khói stag-omega của `vong13-U.yml` (HU_omega_khoi).

**Danh sách phép** = `ca.txt` = 62 ca của 13-W lượt 2 (nhóm a–g, gồm `MD_khong_co` = không cờ nào) + 1 ca mới:

| Ca | np | Nhóm | Lệnh | So với |
|---|---|---|---|---|
| K_omega | 1 | g | `$M` 10 bước `--hspace cg1nmax --bo-giai stag-omega` (ω mặc định 1,5) | 13-U chỉ lưu LOG khói (không loaddisp) → nhánh 2 với mã 77463cce trên cùng máy; thêm so tay các dòng tóm tắt (PEAK LOAD, final load, u dừng) với `2026-12-11-vong13-U/hoi-quy/A_HU_omega_khoi.log` |

**Tiêu chí (cố định trước, y hệt 13-W).** Mỗi ca ĐẠT khi HEAD thoát 0 và:
1. `loaddisp` trùng **từng byte** với ít nhất một tham chiếu đã lưu cùng lệnh, cùng số nhân, và các dòng `H-INVARIANT`
   của log trùng từng byte với log tham chiếu đó (log tham chiếu không có dòng này → chỉ so loaddisp); hoặc
2. không trùng tham chiếu lưu nào (máy runner khác họ làm tròn): chạy lại mã `ref_commit` của ca trên **cùng máy**,
   HEAD trùng từng byte (loaddisp + H-INVARIANT).
Giới hạn biết trước: K_ft (ref ea46ad8) và K_omega (ref 77463cce) có ref_commit trùng bản benchmark_A.py ở HEAD hoặc
gần — nhánh 2 ở đây chỉ chứng tỏ tất định; K_ft còn có thể trùng tham chiếu lưu.

Ngược lại KHÔNG ĐẠT → `git bisect` trên lịch sử main của `code/benchmark_A.py` (ref_commit..HEAD) với lệnh của ca, sửa
tối thiểu (không đổi kết quả run đã xong), hồi quy lại ca đó trên mã đã sửa.

**Chạy.** Dùng lại `.github/workflows/hoi-quy-vong13W.yml` (thêm input `thu_muc`, mặc định giữ đường dẫn 13-W cũ),
`thu_muc=ket-qua/2026-12-15-vong13-W2`, `lan=1`; 3 job (a b c | d | e f g), ảnh ghim `dolfinx/dolfinx:v0.11.0`.
Kết quả ghi vào `lan-1/` (thư mục mới). Nếu trong lúc chạy `benchmark_A.py` trên main lại đổi (vòng 12-C còn chạy) →
chạy thêm `lan=2` trên HEAD mới, cùng danh sách và tiêu chí.

**Rà mã tĩnh (cục bộ, HEAD f327c20).** `py_compile` 31/31 tệp `code/*.py` OK; 48 cờ argparse, không trùng `dest`, không
trùng chuỗi tuỳ chọn; mọi `args.X` dùng đều được khai báo. Workflow chạy lại `py_compile` trên runner (nhóm a b c).
