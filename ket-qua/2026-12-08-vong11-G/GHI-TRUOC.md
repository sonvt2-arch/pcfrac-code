# Vòng 11-G — loại các nút sát đầu khe khỏi cực đại nút (`--hspace cg1nmax_xtip`), khe hình học (ghi trước, 08/12/2026)

Câu hỏi (phản biện v11, điểm yếu #3 "đỉnh nhọn ở nút đầu khe"): cực đại nút (cg1nmax) cho tải đỉnh thấp hơn DG0
(nx200 −16,88 %, nx400 −13,76 %; DG0 768,10 / 733,41 N/mm, `ket-qua/2026-11-17-vong11-A`). Chênh lệch đó do
vài nút sát đầu khe (ψ0+ tại nút đầu khe ~1/h, cực đại nút lấy đúng giá trị kỳ dị) hay do toàn trường?

## Mã
`code/benchmark_A.py --hspace cg1nmax_xtip`: giống hệt cg1nmax (ψ0+ tại nút của từng phần tử kề, max qua phần tử,
H = max từng nút), TRỪ các nút V_d có |x − (0,5; 0,5)| ≤ 2h (Euclid, h = 1/nx; với khe hình học gồm cả nút
bản sao ở mặt trên khe). Ở các nút đó ψ0+ := trung bình số học của ψ0+ tại TÂM các phần tử chứa nút
(điểm của DG0; lưới đều nên bằng trọng số diện tích). H = max(H, ψ0+) như cũ.

Lý do chọn tâm phần tử (DG0) mà không chọn trung bình nút (cg1nmean) ở vùng loại:
trung bình nút vẫn chứa chính giá trị nút kỳ dị ~1/h tại đầu khe (chỉ chia cho số phần tử kề), nên không
"loại" được nó; tâm phần tử cách đầu khe ≥ h/√2 nên bỏ hẳn giá trị kỳ dị, và là điểm đánh giá của DG0 —
đường tham chiếu. Bán kính 2h (theo đề giao): phủ nút đầu khe và hai vòng nút lân cận; với ℓ = 0,01 thì
2h = ℓ (nx200) / ℓ/2 (nx400) — vùng loại ≤ ℓ, khoảng 15 nút, phần còn lại của trường giữ nguyên cg1nmax.

Các đường cũ không đổi lệnh nào (chỉ thêm lựa chọn, nhánh `if` mới và mở rộng điều kiện `cg1nmax` sang tên mới).
Hồi quy: `.github/workflows/hoi-quy-xtip.yml` — mã cũ (17ca36e) vs mới, 40 bước, nx200 khe hình học, dg0,
cg1nmax, cg1nmean, so từng byte loaddisp và H-INVARIANT; kèm thử khói cg1nmax_xtip 5 bước với 1 và 2 nhân.
Kết quả: `hoi-quy/ket-luan.txt`. Ca chính chạy song song; kết quả ca chính CHỈ dùng khi cả ba TRÙNG TỪNG BYTE
và thử khói EXIT=0 (không thì bỏ, sửa mã, chạy lại).

## Ca (ghi trước)
Danh sách `.github/chay-noi-vong11-G.json`, workflow `chay-noi-11D.yml` (log vào `ket-qua/2026-11-24-vong11-D` —
chấp nhận như 11-F):
- KG_xtip_geo_n1: args như KB_cg1nmax_geo_n1 (`chay-noi-vong11-A-geo200.json`) với `--hspace cg1nmax_xtip`.
- KG_xtip_geo_nx400_n1: args như KB_cg1nmax_geo_nx400_n1 (`chay-noi-vong11-A-geo400.json`) với `--hspace cg1nmax_xtip`.
Chuỗi cạn mà chưa qua đỉnh → kích hoạt lại cùng `ds`.

## Đo (không đổi sau khi thấy số)
- F_init (δ 0,10) và F_max: `code/tai_khoi_nut.py`; θ 6ℓ: `code/measure_kink.py --ell 0.01 --dmin 0.2 --x0 0.60 --ve`.
- e = (F_max − F_DG0)/F_DG0 cùng lưới. Báo kèm phần chênh được lấp: r = (F_xtip − F_nmax)/(F_DG0 − F_nmax).
- Phán quyết mỗi lưới (dùng F_max; F_init báo kèm):
  - |e| < 2 % (khớp DG0): "chênh lệch do các nút sát đầu khe".
  - e < −5 % (vẫn lệch cùng dấu với cg1nmax): "không do nút đầu khe (hiệu ứng toàn trường)".
  - e > +5 %: "vượt DG0 — xử lý đầu khe chi phối nhưng không tách được"; báo, không quy nguyên nhân.
  - còn lại (2 % ≤ |e| ≤ 5 %): "lẫn".
- Kết luận chung: hai lưới cùng phán quyết thì lấy phán quyết đó; khác nhau → "lẫn (phụ thuộc lưới)".
  θ báo kèm, không vào phán quyết. Ca không xong: báo, không vào phán quyết. Không viết vào bài báo.

## Bổ sung trước khi có kết quả (08/12, 20:35 UTC)
Hồi quy lần 1 (run 48132114890) treo ở thử khói 2 nhân: `comm.allreduce` trong dòng in XTIP nằm trong
`if comm.rank == 0` (bế tắc khi > 1 nhân; 1 nhân không ảnh hưởng). Đã hủy, sửa (gọi allreduce ở mọi nhân).
Ca chính 1 nhân đang chạy trên bản 0af5371; hồi quy lần 2 thêm phép so từng byte thử khói 1 nhân bản 0af5371 vs
bản sửa — ca chính chỉ dùng khi TRÙNG TỪNG BYTE (cùng các điều kiện cũ); không thì chạy lại ca chính bằng bản sửa.
