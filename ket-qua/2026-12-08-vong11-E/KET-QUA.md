# Vòng 11-E — kết quả (đo theo GHI-TRUOC.md, 08/12/2026)

## B. WU (PF-CZM), khe hình học nx200, lượt KE_WU2_* (lượt KE_WU_* bỏ, xem GHI-TRUOC)
Cả ba ca đã xong đều qua đỉnh ("fracture peak confirmed", EXIT=0). F tính bằng N/mm; F_init (δ 0,10) = F_max ở cả ba ca.

| ca | F_max | u tại đỉnh (mm) | e so DG0 | phán quyết | θ 6ℓ |
|---|---|---|---|---|---|
| dg0 | 1,8595 | 2,10e-3 | — | — | +32,91° |
| cg1nmax | 1,8332 | 1,44e-3 | −1,41 % | khớp | +1,89° |
| cg1nmean | 1,8519 | 1,59e-3 | −0,41 % | khớp | −33,44° |
| cg1 | 1,9201 | 3,00e-3 | +3,26 % | lẫn | −3,73° |

Ghi chú cg1: đỉnh rơi đúng ở u1 = 3,0e-3 (cuối giai đoạn bước mịn; sau đó bước 2,1e-3) nên F_max có thể bị cắt bởi phân giải bước; đo đúng quy tắc, không chỉnh. EXIT=0 (09/12), qua đỉnh.
Bền lưới (nx400, cực đại/trung bình nút khớp; θ không bền lưới): xem ket-qua/2026-12-08-vong11-I/KET-QUA.md. Kết luận B: F của cực đại nút và trung bình nút khớp DG0 với WU; cg1 ghi đè lẫn (+3,26 %).

## A. ghi đè khe nx800 (KE_cg1_geo_nx800_n4) — xong 12/12

Quỹ đạo: trần --dmaxit 200 đến bước 454 (run 48008464039), từ bước 455 trần 40 theo ghi chú 09/12 (ds `chay-noi-vong11-E-800b.json`, run 48456090082); chặng 5–8 của run đó hỏng ngay khi khởi động vì ảnh `dolfinx/dolfinx:stable` lên 0.12 (mpirun prte-rmaps alloc-error) → chạy tiếp từ điểm kiểm bước 534 trên ảnh ghim v0.11.0 (run 48921482280, main 5c3f6dd), xong bước 538.

| đại lượng | giá trị |
|---|---|
| F_init (δ 0,10) = F_max | 699,97 (bước 533, u 5,33e-3); δ 0,05/0,20 trùng; sụt ≥10 % ở bước 534 (624,8) |
| e so KM_dg0 716,74 (báo tạm, KC_dg0 trần 200 chưa xong) | −2,34 % → lẫn |
| θ 6ℓ (`goc_KE_cg1_geo_nx800_n4.txt`, dòng Λ 0,06, cột 5) | −16,06° (2ℓ −16,07°, 4ℓ −16,08°, 10ℓ −15,99°) |
| dãy ghi đè θ 6ℓ nx200 / nx400 / nx800 | −37,81° / −28,16° / −16,06° |

Đọc theo quy tắc ghi trước: |θ800| = 16,06° > 10° → **còn nghiêng**; |θ800| < |θ400| − 5° (23,16°) → **giảm khi mịn**. DG0 cùng lưới (KM_dg0) thẳng. Chính thức "chờ" vì KC_dg0 trần 200 chưa xong; KC trùng KM đến 4 chữ số ở mọi bước 1–548 (11-C), nên báo tạm so KM.
Chưa có luật G cho nx800: trường cuối không được giữ thành artifact (workflow chỉ đo θ bằng thước chính); không bổ sung sau khi thấy số.
Kết luận A: ghi đè vẫn nghiêng rõ ở nx800 nhưng góc giảm đều theo h (−37,8 → −28,2 → −16,1°); tải lẫn (−2,34 %).
