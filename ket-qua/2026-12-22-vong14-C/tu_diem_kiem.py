#!/usr/bin/env python3
"""Vong 14-C: ghi loaddisp_<tag>.txt tu `hist` cua diem kiem buoc moi nhat (ca dung truoc khi ket thuc).
Dung: python3 tu_diem_kiem.py <thu muc ck_tag> <tep ra>"""
import glob
import sys
import numpy as np

ck, ra = sys.argv[1:]
tot = None
for f in glob.glob(f"{ck}/r0of*_s*.npz"):
    with np.load(f) as z:
        if tot is None or int(z["step"]) > tot[0]:
            tot = (int(z["step"]), z["hist"])
np.savetxt(ra, tot[1], header="u_mm  F_N_per_mm  dmax  crack_extension_mm  staggered_its  (tu diem kiem)")
print(f"{ra}: {len(tot[1])} buoc, diem kiem buoc {tot[0]}")
