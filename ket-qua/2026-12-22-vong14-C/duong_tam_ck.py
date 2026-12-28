#!/usr/bin/env python3
"""Vong 14-C: in toa do duong tam (ham duong_tam cua measure_kink, cung tham so) tu diem kiem.
Dung: python3 duong_tam_ck.py <thu muc ck_tag>"""
import os
import sys

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "../../code"))
import goc_tu_diem_kiem as gk  # noqa: E402

xy, d = gk.doc_diem_kiem(sys.argv[1])
# --tron: lam tron toa do 10 chu so (toa do bac tu do cua diem kiem lech nhau co 1e-16 giua cac hang)
if "--tron" in sys.argv:
    xy = np.round(xy, 10)
ell = 0.01
h = ell / 5
tam = gk.mk.duong_tam(xy, d, 0.60, h, dmin=0.2)
print("# x_cot  y_tam  (y_tam-0.5)/ell | trong cot: y_nho_nhat y_lon_nhat cua nut d>=0.5 ; d_max ; y cua d_max")
for x, y in tam:
    s = np.abs(xy[:, 0] - x) <= h / 2 + 1e-12
    hi = s & (d >= 0.5)
    print(f"{x:.4f}  {y:.6f}  {(y-0.5)/ell:+.3f} | {xy[hi,1].min():.5f} {xy[hi,1].max():.5f} ; "
          f"{d[s].max():.3f} ; {xy[s,1][d[s].argmax()]:.5f}")

# bang goc cua measure_kink tren dung (xy, d) nay
gk.mk.doc_xdmf = lambda _p: (xy, d)
sys.argv = ["goc", "khong-dung.xdmf", "--ell", "0.01", "--dmin", "0.2", "--x0", "0.60"]
gk.mk.main()
