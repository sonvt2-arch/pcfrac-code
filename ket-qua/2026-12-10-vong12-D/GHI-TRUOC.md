# Vòng 12-D — độ hụt tải của đánh giá tại nút có gắn với phần tử tứ giác không? (ghi trước, 10/12/2026)

Câu hỏi: trên lưới tứ giác Q1, khe hình học, kéo, cực đại nút (cg1nmax) cho F_max thấp hơn DG0 −16,88 % (nx200) / −13,76 % (nx400),
trung bình nút (cg1nmean) −7,03 % / −5,33 % (`ket-qua/2026-11-17-vong11-A`; DG0 768,10 / 733,41 N/mm). Trên lưới tam giác P1
(crossed, `--cell tri`), cùng khe, cùng tải, độ hụt này còn không?

## Mã
`code/benchmark_A.py`: thêm `_geom_build_tri()` cho `--notch geom --cell tri` (trước đây bị chặn). Cùng khe như `_geom_build`
(nút (i, nx/2), i < nx/2 nhân đôi, bản sao y + 1e-8, mũi khe dùng chung), mỗi ô vuông chia bốn tam giác crossed với nút tâm ô
như `create_unit_square(..., crossed)`. Chỉ thêm hàm và một nhánh `if` đứng trước nhánh cũ; đường cũ không đổi lệnh nào.
Nhánh riêng `claude/vong12-D-tri-geom`. Hồi quy `.github/workflows/hoi-quy-tri-geom.yml`: mã cũ (1980d25) vs mới, 40 bước nx200,
khe hình học tứ giác dg0/cg1nmax/cg1nmean và `--cell tri` khía hàng nút dg0, so từng byte loaddisp và H-INVARIANT;
kèm thử khói tri + khe hình học 5 bước (2 nhân) cho dg0/cg1nmax/cg1nmean. Chỉ gộp main khi cả bốn TRÙNG TỪNG BYTE và khói EXIT=0.

## Ca (ghi trước)
`.github/chay-noi-vong12-D.json`, workflow `chay-noi-11D.yml` (log vào `ket-qua/2026-11-24-vong11-D`, chấp nhận), 4 nhân mỗi ca
(lưới tam giác lớn gấp ~2 lần số nút; so sánh chỉ trong cùng lưới tam giác nên số nhân không vào phán quyết):
args như KB_*_geo_* (`chay-noi-vong11-A-geo200.json`, `-geo400.json`, `-tip.json`) + `--cell tri`:
TD_{dg0,cg1nmax,cg1nmean}_trigeo_nx{200,400}. Chuỗi cạn chưa qua đỉnh → tải ck11d-<tag> vào ket-qua/diem-kiem và kích hoạt lại.

## Đo (không đổi sau khi thấy số)
- F_init (δ 0,10), F_max: `code/tai_khoi_nut.py`; θ 6ℓ: `code/measure_kink.py --ell 0.01 --dmin 0.2 --x0 0.60 --ve` (báo kèm).
- e_tri = (F_max − F_max,DG0-tri)/F_max,DG0-tri, cùng lưới tam giác. e_quad = số tứ giác ở trên.
- (A) cực đại nút so DG0 cùng lưới tam giác: |e| < 2 % khớp, > 5 % lệch, còn lại lẫn.
- (B) so với tứ giác: "cùng dấu, cùng bậc" ⇔ sign(e_tri) = sign(e_quad) và 0,5 ≤ e_tri/e_quad ≤ 2.
- Phán quyết mỗi lưới (dùng cg1nmax):
  - "KHÔNG gắn với tứ giác": (A) = lệch hoặc lẫn, và (B) cùng dấu cùng bậc.
  - "GẮN với tứ giác": (A) = khớp.
  - còn lại: "lẫn".
- Kết luận chung: hai lưới cùng phán quyết thì lấy phán quyết đó; khác → "lẫn (phụ thuộc lưới)".
- cg1nmean: áp cùng (A), (B), báo kèm, không vào kết luận chung. F_DG0 tri so F_DG0 quad: báo kèm.
- Ca không xong qua đỉnh: báo, không vào phán quyết. Không viết vào bài báo.

## Theo dõi
- 10/12 18h20: lần gộp đầu (452d400) chép nguyên tệp của nhánh nên LỠ XOÁ `--refine-tip` (12-A) và `--stagtol` (12-I) khỏi main
  trong ~3 phút; đã huỷ run 48614286130 (khởi động trên commit lỗi) và sửa ngay: khôi phục benchmark_A.py của main trước đó
  (ad92f33) + chỉ chèn đúng hàm `_geom_build_tri` và nhánh `if` đã hồi quy (cùng văn bản), thêm chặn `--refine-tip` với `--cell tri`.
  Diff so ad92f33: chỉ 1 dòng `if` → `elif`, còn lại là thêm. Hồi quy (so 1980d25) vẫn áp dụng vì phần thay đổi giống hệt về văn bản.
- 11/12 22h (trước khi thấy F_max nx400): cả ba ca nx400 tam giác dừng ở bước 133 (u = 1,33e-3, còn đàn hồi, d < 0,01) vì
  21 bước bộ giải hư hỏng chạm trần 40 vòng (SNES=-5) → vượt `--maxbad`. nx200 không có bước hỏng nào. Huỷ run 48614446959
  (nx200 đã qua đỉnh ở chặng 1, giữ số đó). Chạy lại ba ca nx400 với cờ có sẵn `--dmaxit 200` (như cách xử lý vòng 11-C),
  tag TD2_*, `.github/chay-noi-vong12-D2.json`, ảnh dolfinx v0.11.0 (đã ghim ở main). Quy tắc đo và phán quyết không đổi.
