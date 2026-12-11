#!/usr/bin/env python3
"""do_L.py -- thuoc do vong 13-X (tam chu L).  Ghi truoc: ket-qua/2026-12-11-vong13-X/GHI-TRUOC.md.
Chi can numpy.  Dau vao: duong_<tag>.npz (benchmark_L.py) va loaddisp_<tag>.txt.

Duong tam: moi cot luoi x = k h trong [30, 240] mm; neu max d tren cot >= 0.9 thi
y_c = trung binh trong so d cua cac nut d >= 0.9 trong +-2 ell quanh argmax.
  Hd   : Hausdorff roi rac giua hai tap diem duong tam (mm, va /ell).
  y125, y30 : y_c tai cot gan x = 125, x = 30 (khong co -> nan).
  th_*: goc (do) cua duong thang khop binh phuong toi thieu tren cac cua so x [200,240], [100,150],
        [30,70]; duong = di len khi sang trai: atan2(-(dy/dx), 1).
  xmin : x nho nhat co d >= 0.95.
Dung: python3 do_L.py DIR tag_X tag_DG0 [...]  (so sanh tung cap X voi DG0); in mot dong/tag.
"""
import sys, math
import numpy as np


def duong(npz):
    z = np.load(npz)
    x, d, h, ell = z["x"], z["d"], float(z["h"]), float(z["ell"])
    P = []
    for k in range(int(round(30 / h)), int(round(240 / h)) + 1):
        xc = k * h
        m = np.abs(x[:, 0] - xc) < 1e-6
        if not m.any():
            continue
        y, dd = x[m, 1], d[m]
        if dd.max() < 0.9:
            continue
        y0 = y[np.argmax(dd)]
        s = (dd >= 0.9) & (np.abs(y - y0) <= 2 * ell)
        P.append((xc, float(np.sum(y[s] * dd[s]) / np.sum(dd[s]))))
    xm = x[d >= 0.95, 0]
    return np.array(P).reshape(-1, 2), ell, (float(xm.min()) if xm.size else math.inf)


def yat(P, x0):
    if not len(P):
        return math.nan
    i = np.argmin(np.abs(P[:, 0] - x0))
    return P[i, 1] if abs(P[i, 0] - x0) <= 5.0 else math.nan


def goc(P, a, b):
    s = P[(P[:, 0] >= a) & (P[:, 0] <= b)] if len(P) else P
    if len(s) < 3:
        return math.nan
    k = np.polyfit(s[:, 0], s[:, 1], 1)[0]
    return math.degrees(math.atan2(-k, 1.0))


def hausdorff(A, B):
    if not len(A) or not len(B):
        return math.nan
    D = np.hypot(A[:, None, 0] - B[None, :, 0], A[:, None, 1] - B[None, :, 1])
    return float(max(D.min(1).max(), D.min(0).max()))


def fmax(txt):
    a = np.loadtxt(txt, ndmin=2)
    i = int(np.argmax(np.abs(a[:, 1])))
    return abs(a[i, 2]), a[i, 0], a[-1, 0], abs(a[-1, 2])


def main():
    D, tags = sys.argv[1], sys.argv[2:]
    ref = tags[-1]
    Pr, ell, _ = duong(f"{D}/duong_{ref}.npz")
    Fr = fmax(f"{D}/loaddisp_{ref}.txt")[0]
    print("# tag | F_max kN | u_dinh | u_cuoi | F_cuoi kN | e % | xmin | y125 | y30 | th200-240 | th100-150 | th30-70 | Hd mm | Hd/ell")
    for t in tags:
        P, ell, xm = duong(f"{D}/duong_{t}.npz")
        F, ud, uc, Fc = fmax(f"{D}/loaddisp_{t}.txt")
        Hd = hausdorff(P, Pr)
        print(f"{t} | {F:.4f} | {ud:.4f} | {uc:.4f} | {Fc:.4f} | {100*(F-Fr)/Fr:+.2f} | {xm:.1f} | "
              f"{yat(P,125):.1f} | {yat(P,30):.1f} | {goc(P,200,240):.1f} | {goc(P,100,150):.1f} | "
              f"{goc(P,30,70):.1f} | {Hd:.2f} | {Hd/ell:.2f}")


if __name__ == "__main__":
    main()
