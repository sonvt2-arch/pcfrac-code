# Vòng 11-I — kiểm thang lực WU (đọc mã, không chạy; 08/12/2026)

Câu hỏi: lượt KE_WU2_* (11-E) cho F_max ≈ 1,86 N/mm, AT2 cùng khe hình học nx200 ≈ 768 N/mm. Thang WU có đúng vật lý không?

## Kết luận: THANG ĐÚNG — không lỗi mã/đơn vị. Nhưng bộ tham số là "lai" (xem cảnh báo).

## Bằng chứng (code/benchmark_A.py)
| mục | dòng | giá trị ở KE_WU2 |
|---|---|---|
| ft cố định trong mã, **không có cờ --ft** | 157 `ft = 3.5` | 3,5 MPa (bê tông) |
| E, ν, Gc ghi đè từ dòng lệnh | 161–166 | `--E 210000 --nu 0.3 --Gc 2.7` (thép, Miehe 2010) |
| w_c = 2Gc/ft | 199 | 1,543 mm (log: "w_c = 1.54286") |
| a1 = 4 E Gc/(π ℓ ft²), a2 = −0,5 (mềm tuyến tính), c_w = π, w = 2d − d² | 613–625 | a1 = 5,893·10⁶ (log khớp) |
| H_crit = 2Gc/(π ℓ a1) phải = ft²/(2E) | 899–903 | log: 2,9167e-05 = 2,9167e-05 → chuẩn hoá đúng |
| ψ⁺ Amor dùng K = λ+μ (ψ⁺ = năng lượng toàn phần khi tr ε > 0) | 563–596 | — |
| lực phản lực = công ảo ∫ g(d)σ₀(u):ε(v) với v_y = 1 trên cạnh trên | 847–862 | tổng lực trên bề dày đơn vị → N/mm |

Mẫu 1×1 mm, khe hình học y = 0,5, x < 0,5 → dây chằng b = 0,5 mm.

## Ước giải tích thô
- l_ch = E Gc/ft² = 46 286 mm ≫ b = 0,5 mm (≈ 9·10⁴ lần) → mẫu "không nhạy khe", bền tiết diện thực chi phối: F ≈ ft·b = **1,75 N/mm**.
- Chính xác hơn với biến dạng phẳng + ψ⁺ Amor (ngưỡng H = ft²/2E đạt tại σ = ft/√(1−ν²)): F ≈ 0,5·3,5/√0,91 = **1,83 N/mm**.
- Đo: 1,8595 (dg0), 1,8332 (cg1nmax), 1,8519 (cg1nmean) → lệch +1,4 %…−0,1 % so 1,83. Khớp.
- AT2 không có ft; ứng suất tới hạn 1D σ_c = (9/16)√(E Gc/(3ℓ)) ≈ 2 445 MPa → F ≤ σ_c·b ≈ 1 220 N/mm, tập trung ở mũi khe hạ xuống 768 → đúng bậc. Tỉ lệ 768/1,86 ≈ 410 ≈ σ_c/ft ≈ 700 nhân hệ số khe: hợp lý. Hai mô hình khác nhau vì "độ bền" khác nhau ~700 lần, không phải lỗi.

## Cảnh báo (ảnh hưởng cách đọc kết luận WU, không phải lỗi)
1. Tham số lai: ft bê tông (3,5 MPa, cứng trong mã) + E, Gc thép → l_ch ≈ 46 m, w_c = 1,54 mm > kích thước mẫu. Vùng quá trình phủ toàn bộ dây chằng; bài toán là bài toán bền (đạt ft gần như đồng thời trên dây chằng), không phải bài toán lan nứt.
   - Hệ quả: F_max gần như không nhạy cách lưu H (giải thích e −1,4 %/−0,4 %), nhưng hướng nứt θ kém xác định — dg0 +32,9° và cg1nmean −33,4° gần đối xứng gương, gợi ý chọn nhánh tuỳ nhiễu số chứ không do sơ đồ H.
   - Nếu thầy muốn WU mang ý nghĩa vật lý (so được với AT2), cần bộ (E, Gc, ft) tương thích, vd thép ft ~ σ_c AT2, hoặc bê tông E 25 000/Gc 0,016 (mặc định mã: l_ch ≈ 33 mm vẫn ≫ mẫu). Đòi hỏi thêm cờ --ft (sửa mã) — chưa làm.
2. nx200 có h/ℓ = 0,5 (mã cảnh báo muốn ≤ 0,2). nx400 → 0,25. Việc 2 (KI_*) kiểm đúng điểm này.

Theo chỉ thị: thang đúng → làm Việc 2 (xem GHI-TRUOC.md).
