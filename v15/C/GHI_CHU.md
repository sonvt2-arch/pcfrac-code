# Lựa chọn trong khi chạy
- C2, nx 400: lần đầu dừng ở u = 7,7e-4 (cg1) và 1,55e-3 mm (dg0) do ngưỡng mặc định `--maxbad 20` (SNES=-5, pha đàn hồi). Chạy lại với `--maxbad 100000` như tiền lệ của kho mã cho lưới mịn; bộ giải giữ nguyên, tiêu chí không đổi. Lần chạy dở không dùng.
- Trần 20 giờ máy: mỗi ca surfing cần 7.000–9.000 vòng so le (theo log vong14-B), không đủ cho cả 11 ca. Thứ tự chạy: cg1l2 h/ℓ = 1/2, 1/4, 1/8; rồi đối chứng nếu còn giờ; bỏ 1/16 (TIEU_CHI cho phép).
- C3: dừng AH200 sau bước 606 (đã qua bước đổi dấu 177); phần sau không cần cho tiêu chí.
- C2: `chot_som.sh` ghi trường d từ tiến trình đang chạy (gdb, Py_AddPendingCall) và dừng ca khi vết (d > 0,5) tới x >= 0,76 mm, tức đủ cửa sổ 6 ell; đỉnh tải đã nằm trước đó (cột `chot_som`). Lần chạy đầu của cg1 nx200 bị chốt quá sớm (x = 0,645) nên đã chạy lại từ đầu.
- C1: dừng cg1l2 h/ℓ = 1/8 ở bước 43/80 (chưa tới cửa sổ đo 61–80): mỗi vòng so le khoảng 13 s và giải hư hỏng luôn thất bại SNES, còn cần chừng 27 giờ, vượt trần. Đối chứng chỉ chạy dg0 h/ℓ = 1/2; bỏ quad và dg0 h/ℓ = 1/4.
- C2: lúc 00:35 UTC dừng dg0 nx400 ở bước 438 (chưa tới đỉnh, không kịp trần); lõi đó chuyển cho đối chứng dg0 surfing h/ℓ = 1/2.
- C2: lúc 03:55 UTC dừng cg1 nx400 ở bước 478 (chưa tới đỉnh, sắp hết trần 20 giờ máy).
