# v14: đo độ dai biểu kiến và luật chuyển giao (30/12/2026)
- `TIEU_CHI.md`: tiêu chí khóa trước (phần A, B ghi 30/12/2026 lúc 16:15 UTC, trước khi chạy ca kiểm và tải số liệu đo; dấu thời gian ở kho làm việc riêng, commit 7716fc8; phần C khóa sau khi phần B trượt, trước khi chạy C).
- `code/pf2d.py`: mã phase-field AT2 độc lập (cần numpy, scipy, pypardiso). `mieng_K.py`: bài toán mũi khe. `ketcau.py`: mẫu và tải Griffith. `sent.py`: SENT. `kiem_g.py`: kiểm Griffith với sổ tay. `phan_tich.py A C`: đối chiếu. `hinh_cuoi.py`: Hình 8, 9. `doc_gregoire.py`: rút tải đỉnh từ dữ liệu Zenodo 24785838 (CC BY 4.0).
- `ket_qua/*.csv`: mọi số của bài: kappa, sent, tap_kiem, doi_chieu_A, gregoire_do, gregoire_du_bao_mu, gregoire_hieu_chinh, doi_chieu_C.
- `log/`: đầu ra gốc của các lần chạy. `phan_tich.py D`: quy tắc độ hụt theo dây chằng (tìm sau khi chạy).

Số đo ở `ket_qua/gregoire_do.csv` rút từ: Grégoire, D., Rojas Solano, L. B., Pijaudier-Cabot, G., doi:10.5281/zenodo.24785838, giấy phép CC BY 4.0; chỉ giữ tải đỉnh và tải chia bề rộng.

English: independent AT2 phase-field code, crack-tip problem, transfer-law test and concrete-beam comparison (Sections S27 and S28 of the paper).
