# Vòng 12-F — nhật ký chạy
- 10/12 17:13Z: run 48601581197 (chay-noi-11D, :stable = digest 2ae4bfbc… = v0.11.0). Chặng 1–2 chạy bình thường trên v0.11.0 (digest kiểm trong log job).
- 11/12: ảnh :stable lên 0.12.0 → chặng 3–4 EXIT=1 ngay khi khởi động (prte-rmaps-base:alloc-error), không tính bước nào, điểm kiểm cuối chặng 2 nguyên vẹn (quad bước ~394, cg1l2 ~420, cg1avg ~403).
- 11/12 ~22:00Z: hủy run, tải artifact ck11d-KL_* (điểm kiểm cuối chặng 2, v0.11.0) vào ket-qua/diem-kiem, kích hoạt lại từ main ebf0d9c+ (ghim v0.11.0). Toàn bộ bước tính đều trên v0.11.0, cùng mã, cùng args → không ảnh hưởng điều kiện "sạch".
