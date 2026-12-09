# Vòng 11-G — kết quả (đo theo GHI-TRUOC.md)

Hồi quy lần 2 (run 48154299904): ĐẠT — dg0, cg1nmax, cg1nmean cũ vs mới trùng từng byte; thử khói
cg1nmax_xtip 1 và 2 nhân EXIT=0 (15 nút trong 2h); thử khói 1 nhân bản 0af5371 (bản ca chính chạy) trùng từng
byte bản sửa → ca chính (run 48132120403) dùng được. Ghi chú: khói 1 nhân vs 2 nhân không trùng byte
(F lệch ~1e-8 tương đối; dmax ~3e-6 lệch ~15 %) — chỉ báo kèm, ca chính đều 1 nhân.

Lệnh đo: `code/tai_khoi_nut.py`; θ từ `goc_<tag>.txt` (`measure_kink.py --ell 0.01 --dmin 0.2 --x0 0.60 --ve`,
do workflow chạy), log/loaddisp ở `ket-qua/2026-11-24-vong11-D`.

| ca | lưới | F_init (δ 0,10) | F_max | cg1nmax | DG0 | e | r | phán quyết | θ 6ℓ |
|---|---|---|---|---|---|---|---|---|---|
| KG_xtip_geo_n1 | nx200 | 768,06 | 768,06 | 638,44 | 768,10 | −0,005 % | 1,000 | chênh lệch do các nút sát đầu khe | 0,37° |
| KG_xtip_geo_nx400_n1 | nx400 | 719,36 | 719,36 | 632,49 | 733,41 | −1,92 % | 0,861 | chênh lệch do các nút sát đầu khe | 0,14° |

e = (F_max − F_DG0)/F_DG0; r = (F_xtip − F_nmax)/(F_DG0 − F_nmax) (phần chênh được lấp). u tại đỉnh:
xtip 5,950e-3, DG0 5,940e-3, cg1nmax 4,830e-3 mm.

Kết luận chung (hai lưới cùng phán quyết): chênh lệch tải đỉnh của cực đại nút do các nút sát đầu khe. nx400 đo bởi session mẹ 09/12 (|e| sát ngưỡng 2 %). Không viết vào bài báo.
