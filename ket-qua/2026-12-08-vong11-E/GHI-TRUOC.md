# Vòng 11-E — ghi đè trên khe hình học nx800 và mô hình có ngưỡng WU (ghi trước, 08/12/2026)

Hai điểm yếu của bài v11 (`drafts/_vtn_fead/05_toan_van/ban_rap_v11.md`): (A) góc nghiêng của ghi đè trên khe hình học mới có 2 lưới
(−37,81° nx200, −28,16° nx400); (B) bài chỉ dùng AT2 Amor, chưa có mô hình có ngưỡng.

## Mã
Không sửa mã. `--model WU` có sẵn trong `code/benchmark_A.py` (tham số WU mặc định trong mã; in `H_crit` và ft²/(2E) để kiểm chuẩn hoá).
Workflow `chay-noi-11D.yml` (input `ds`) ghi kết quả vào thư mục 11-D (`ket-qua/2026-11-24-vong11-D`) — chấp nhận, ghi rõ ở đây.
Danh sách: `.github/chay-noi-vong11-E-800.json` (4 nhân) và `.github/chay-noi-vong11-E.json` (1 nhân) trong pcfrac-code.

## Ca (ghi trước)
**A.** KE_cg1_geo_nx800_n4: args như KD_cg1l2_geo_nx800_n4 (`chay-noi-vong11-D-800.json`) nhưng `--hspace cg1`
(giữ `--maxbad 100000 --dmaxit 200 --do-B B_<tag> --dung-tip 100`). So: KB_cg1 nx200/nx400 và KC_dg0_geo_nx800_n4 (trần 200, nếu xong; kèm KM_dg0 716,74).
**B.** `--model WU`, khe hình học nx200, 1 nhân, `--split amor`, `--notch geom`, `--hspace` ∈ {dg0, cg1, cg1nmax, cg1nmean}; tag `KE_WU_<hspace>_geo_n1`.
Trước khi chạy cả bốn: thử cục bộ 2 bước hoặc 1 job ngắn để chắc WU + `--notch geom` chạy được và chọn `--umax` đủ qua đỉnh.

## Đo (quy tắc ghi trước, không đổi sau khi thấy số)
- F_init (δ 0,10) và F_max: `code/tai_khoi_nut.py`. e = (F − F_DG0)/F_DG0, so DG0 cùng lưới/cùng mô hình/cùng trần: |e| < 2 % "khớp", > 5 % "lệch", còn lại "lẫn".
- θ 6ℓ: `code/measure_kink.py --ell 0.01 --dmin 0.2 --x0 0.60 --ve`, kèm luật G (`code/goc_bien_chung.py --ell 0.01`).
- **A.** Đọc góc như "Bổ sung 20/11" của `doc/CA-VONG11-A-2026-11-17.md`: "còn nghiêng" nếu |θ| > 10°, "hết" nếu < 2°;
  "giảm khi mịn" nếu |θ800| < |θ400| − 5°. Nếu KC_dg0 nx800 chưa xong: "chờ", báo tạm so KM_dg0.
- **B.** Phán quyết e_init và e_max của cg1/cg1nmax/cg1nmean so DG0 WU nx200 theo 2 %/5 %; θ báo kèm.
- Ca không xong: báo, không vào phán quyết. Không viết vào bài báo.

## Theo dõi
- 08/12: ghi trước (bản gốc Pervious-Concrete doc/CA-VONG11-E-2026-12-08.md), chép sang đây; session con chạy tiếp từ pcfrac-code.
- 08/12 (session con): không có dolfinx cục bộ → không thử cục bộ; chọn tham số WU theo mã (ft mặc định 3,5; w_c = 2Gc/ft = 0,00154 mm; u đàn hồi ≈1,7e-5): `--n1 100 --u1 0.0003` (bước 3e-6 ≈ 0,2·u_el, phân giải đỉnh), `--steps 700 --umax 0.005` (≈3,2 w_c, qua đỉnh và kéo nứt qua ligament). Không đặt --ft (mặc định 3,5). Lý do: mặc định mã `umax=3w_c`; các tham số AT2 (u1 0,001, umax 0,008) quá lớn cho WU. Kiểm bằng log chặng 1 sau khi kích hoạt; nếu lỗi/không qua đỉnh sẽ ghi và chỉnh trước khi đo (không đổi ngưỡng).
- 08/12 13:20 SỬA tham số WU (lỗi tính tay của tôi: w_c = 2Gc/ft = 1,543 mm, không phải 0,00154 mm). Lượt đầu (tag KE_WU_*, umax 0,005) chỉ đến 0,3 % w_c: F phẳng ~1,86 MPa, d_tip ≈ 0,001, nứt chỉ 0,2ℓ, mã báo "Raise --umax" → KHÔNG dùng để đo (chưa số liệu nào được phán quyết; ngưỡng không đổi). Đã huỷ lượt đó, chạy lại với tag KE_WU2_<hspace>_geo_n1: `--n1 100 --u1 0.003 --steps 1500 --umax 3.0` (≈2 w_c; đỉnh ở u≈1,4e-3 nằm trong giai đoạn mịn). Ca A (nx800 cg1) không đổi, đang chạy.

- 09/12 21h30 (session mẹ, TRƯỚC khi có đỉnh): ở nx800 với --dmaxit 200, sát đỉnh mỗi chặng 5h20 chỉ được 1–4 bước (stagg ~100+, SNES = −5 liên tục) → không xong trong ngân sách. 11-C cho thấy trần không đổi quỹ đạo: KC_dg0 nx800 (trần 200) trùng KM_dg0 (trần 40) đến 4 chữ số thập phân ở mọi bước 1–547 (547 = bước đỉnh của KM, 716,74). Vì vậy khi chuỗi hiện tại cạn (chặng 8), chạy tiếp TỪ ĐIỂM KIỂM cuối với --dmaxit 40 (ds `.github/chay-noi-vong11-<D|E>-800b.json`, chỉ đổi trần). Quy tắc đo, ngưỡng không đổi; báo bước chuyển trần cạnh kết quả.
