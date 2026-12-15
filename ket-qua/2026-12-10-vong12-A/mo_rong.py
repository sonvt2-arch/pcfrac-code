#!/usr/bin/env python3
"""Vong 12-A (ii): e(h) mo rong voi luoi lam min cuc bo (k=1,2,3). Quy tac: GHI-TRUOC.md."""
import numpy as np
h = ["1/200", "1/400", "1/800 deu", "1/800 cb", "1/1600 cb", "1/3200 cb"]
D = [768.10, 733.41, 716.74, 716.76, 709.16, 705.31]
X = [638.44, 632.49, 644.04, 643.97, 658.58, 672.66]
M = [714.08, 694.34, 691.33, 691.34, 693.76, 696.87]
U = {"dg0": 716.74, "cg1nmax": 644.04, "cg1nmean": 691.33}
print("Kiem chuan k=1 vs nx800 deu:")
for n, f in (("dg0", D[3]), ("cg1nmax", X[3]), ("cg1nmean", M[3])):
    print(f"  {n}: {f:.2f} vs {U[n]:.2f}: {100*(f-U[n])/U[n]:+.3f} %  -> {'tin' if abs(f-U[n])/U[n] < 0.01 else 'khong tin'}")
d1, d2 = D[3]-D[4], D[4]-D[5]; p = np.log(d1/d2)/np.log(2); Finf = D[5]-d2/(2**p-1)
gci = 1.25*abs(d2)/(2**p-1)/D[5]*100
print(f"Richardson DG0 (k1,k2,k3): p = {p:.3f}, F_inf = {Finf:.2f}, GCI = {gci:.2f} %")
print("| h dau khe | DG0 | cg1nmax | e_nmax (DG0 cung luoi) | e_nmax (F_inf moi) | cg1nmean | e_nmean (DG0) | e_nmean (F_inf moi) |")
print("|---|---|---|---|---|---|---|---|")
en, em = [], []
for i in range(6):
    a = 100*(X[i]-D[i])/D[i]; b = 100*(M[i]-D[i])/D[i]
    if i != 2: en.append(a); em.append(b)
    print(f"| {h[i]} | {D[i]:.2f} | {X[i]:.2f} | {a:+.2f} | {100*(X[i]-Finf)/Finf:+.2f} | {M[i]:.2f} | {b:+.2f} | {100*(M[i]-Finf)/Finf:+.2f} |")
hh = np.array([1/200, 1/400, 1/800, 1/1600, 1/3200])
for ten, e in (("cg1nmax", np.array(en)), ("cg1nmean", np.array(em))):
    q1, q2 = e[2]-e[3], e[3]-e[4]
    pp = np.log(q1/q2)/np.log(2) if q1*q2 > 0 else float("nan")
    s = f"{ten}: e = {' / '.join(f'{v:+.2f}' for v in e)}; Richardson 3 luoi min (1/800,1/1600,1/3200): p = {pp:.3f}"
    if 0.5 <= pp <= 4:
        s += f", e(0) = {e[4]+(e[4]-e[3])/(2**pp-1):+.2f}, GCI = {1.25*abs(q2)/(2**pp-1):.2f} diem"
    else:
        s += " (ngoai [0,5; 4]: khong ap dung)"
    b, a = np.polyfit(np.log2(hh[2:]), e[2:], 1)
    s += f"; log (3 luoi min): e = {a:+.2f} {b:+.3f}*log2 h, e=0 tai h* = 1/{1/2**(-a/b):.0f}"
    mono = all(abs(e[i+1]) < abs(e[i]) for i in range(4))
    s += f"; |e| giam don dieu 5 luoi: {mono}"
    print(s)
