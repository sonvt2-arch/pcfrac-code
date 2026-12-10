# Vòng 12-M — tách "max theo thời gian" và "staggered một lượt" khỏi độ hụt tải nút (ghi trước, 10/12/2026)

Mở bởi 12-K (`ket-qua/2026-12-10-vong12-K/DIEM-YEU-MOI.md`, điểm N2 + N3). Không trùng 12-I (split/bước tải/--stagtol).
Tham chiếu cũ (amor, lặp staggered đến hội tụ, trần 200; `ket-qua/2026-11-17-vong11-A`, khe hình học nx200, 1 nhân):
F_max DG0 768,10; cg1nmax 638,44 (e₀ = −16,88 %); cg1nmean 714,08 (e₀ = −7,03 %) N/mm.

Args gốc mọi ca = KB_*_geo_n1: `--model AT2 --ell 0.01 --grip clamp --split amor --sharpnotch --E 210000 --nu 0.3
--Gc 2.7 --n1 100 --u1 0.001 --load tension --steps 800 --umax 0.008 --nx 200 --hspace <S> --notch geom
--do-B B_<tag> --dung-tip 100`. Workflow `chay-noi-11D.yml`, tệp `.github/chay-noi-vong12-M-a.json` / `-b.json`.

## (a) N2 — bỏ max theo thời gian, giữ VI
Câu hỏi: độ hụt của cg1nmax/cg1nmean có còn khi H := ψ0+ hiện tại (đúng điểm/cách lưu của sơ đồ), ràng buộc
d ≥ d_cũ giữ nguyên? Còn → độ hụt do điểm đánh giá không gian, không do max theo thời gian khuếch đại.
- Mã: cờ mới `--khong-lich-su` (mặc định tắt): THÊM một dòng sau `H = max(H, ψ)` ghi đè `H = ψ` khi bật; đường cũ
  không đổi lệnh nào. Nhánh `vong12-M-khong-lich-su`; hồi quy `.github/workflows/hoi-quy-khong-lich-su.yml`
  (main cũ vs nhánh mới, 40 bước, dg0 + cg1nmax, so từng byte loaddisp và H-INVARIANT; khói `--khong-lich-su` 5 bước).
  Gộp main CHỈ khi trùng từng byte và khói EXIT=0; sau đó mới kích hoạt (a).
- Ca: tag `M12A_NH_<S>_geo_n1`, S ∈ {dg0, cg1nmax, cg1nmean}, args gốc + `--khong-lich-su`.
- e_S^NH = (F_S^NH − F_DG0^NH)/F_DG0^NH (DG0 cùng cờ); Δe = e_S^NH − e₀_S (điểm %).
- Phán quyết từng S (cg1nmax chính, cg1nmean kèm):
  |Δe| < 2 và e_S^NH < 0 → "max thời gian không góp (độ hụt do điểm đánh giá không gian)";
  |Δe| > 5 hoặc e_S^NH ≥ 0 → "max thời gian góp chính"; còn lại → "góp một phần".

## (b) N3 — staggered MỘT lượt/bước
Câu hỏi: dấu/độ lớn e của cg1nmax còn ở sơ đồ staggered một lượt phổ biến (Miehe 2010)?
- Mã main sẵn có: `--maxstagg 1`. `--maxbad` chỉ đếm lần giải hư hỏng SNES thất bại (không đếm staggered chưa hội tụ),
  vẫn đặt `--maxbad 100000` ở cả hai ca để không dừng sớm (không ảnh hưởng số trước điểm dừng).
- Ca: tag `M12B_S1_<S>_geo_n1`, S ∈ {dg0, cg1nmax}, args gốc + `--maxstagg 1 --maxbad 100000`.
- e^S1 = (F_cg1nmax^S1 − F_DG0^S1)/F_DG0^S1; Δe = e^S1 − (−16,88) (điểm %).
- Phán quyết: e^S1 < 0 và |Δe| < 2 → "giữ cả dấu lẫn độ lớn"; e^S1 ≤ −5 % và |Δe| ≥ 2 → "giữ dấu, độ lớn đổi";
  e^S1 > −2 % → "mất (khớp hoặc đổi dấu)"; còn lại → "lẫn".

## Đo (không đổi sau khi thấy số)
- F_max bằng `code/tai_khoi_nut.py` trên loaddisp; θ 6ℓ bằng `code/measure_kink.py --ell 0.01 --dmin 0.2 --x0 0.60 --ve` (báo kèm,
  không vào phán quyết). Kèm: độ dịch DG0 của mỗi biến thể so 768,10.
- Ca không xong: báo, không vào phán quyết. Không viết vào bản thảo.

## Theo dõi (thêm sau, không đổi nội dung trên)
- 10/12 17:20Z: kích hoạt (b). 18:25Z: hồi quy `--khong-lich-su` TRÙNG TỪNG BYTE (dg0, cg1nmax), khói EXIT=0
  (`hoi-quy/ket-luan.txt`) → gộp nhánh vào main (merge chỉ thêm 8 dòng) → kích hoạt (a).
