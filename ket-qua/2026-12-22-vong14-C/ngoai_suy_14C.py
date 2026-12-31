#!/usr/bin/env python3
"""Vong 14-C: ngoai suy F_max cua DG0, cuc dai nut, trung binh nut tren k = 0..4. Quy tac: GHI-TRUOC.md.
Dung: python3 ngoai_suy_14C.py   (doc loaddisp_L14C_*.txt cung thu muc; k = 0..3 la so cua 12-A)."""
import os
import numpy as np

D = os.path.dirname(os.path.abspath(__file__))
F = {"dg0": [733.41, 716.76, 709.16, 705.31], "cg1nmax": [632.49, 643.97, 658.58, 672.66],
     "cg1nmean": [694.34, 691.34, 693.76, 696.87]}
H = np.array([(1 / 400) / 2 ** k for k in range(5)])


def fmax(tag):
    p = os.path.join(D, f"loaddisp_{tag}.txt")
    return float(np.abs(np.loadtxt(p, ndmin=2)[:, 1]).max()) if os.path.exists(p) else None


print("## Doi chung ma (k = 1)")
ok = {}
for h in F:
    f = fmax(f"L14C_{h}_k1")
    ok[h] = f is not None and abs(f - F[h][1]) / F[h][1] <= 1e-4
    print(f"- {h}: {f} so {F[h][1]} -> {'DAT' if ok[h] else 'CHUA DAT'}")
    f4 = fmax(f"L14C_{h}_k4")
    if f4 is not None:
        F[h].append(f4)


def fit(f, ks, p):
    return float(np.polyfit(H[ks] ** p, np.array(f)[ks], 1)[1])


def p_tu_do(f, ks):
    d1, d2 = f[ks[0]] - f[ks[1]], f[ks[1]] - f[ks[2]]
    return float(np.log2(d1 / d2)) if d1 * d2 > 0 else None


if len(F["dg0"]) < 5:
    raise SystemExit("chua co dg0 k = 4")
g = F["dg0"]
FD = {"p = 1, k3-4": fit(g, [3, 4], 1.0)}
p = p_tu_do(g, [2, 3, 4])
if p is not None and 0.5 <= p <= 4:
    FD["p tu do, k2-4"] = g[4] + (g[4] - g[3]) / (2 ** p - 1)
lo, hi = min(FD.values()), max(FD.values())
print(f"\n## F_D vo han: {', '.join(f'{k}: {v:.2f}' for k, v in FD.items())}; p tu do = {p}")

print("\n## F_max va e_k (%) so DG0 cung luoi")
for h in F:
    print(f"- {h}: " + " / ".join(f"{x:.2f}" for x in F[h]))
    if h != "dg0":
        print("  e: " + " / ".join(f"{100*(x-y)/y:+.2f}" for x, y in zip(F[h], g)))
    print("  bac dia phuong: " + " / ".join(str(p_tu_do(F[h], [k, k+1, k+2]) and round(p_tu_do(F[h], [k, k+1, k+2]), 3))
                                        for k in range(len(F[h]) - 2)))

for h in ("cg1nmax", "cg1nmean"):
    f = F[h]
    if len(f) < 5:
        print(f"\n## {h}: khong co k = 4"); continue
    M = {}
    for q in (0.5, 1.0):
        M[f"p = {q}, k3-4"] = fit(f, [3, 4], q)
        M[f"p = {q}, k2-4"] = fit(f, [2, 3, 4], q)
    p = p_tu_do(f, [2, 3, 4])
    if p is not None and 0.15 <= p <= 2:
        M["p tu do, k2-4"] = f[4] + (f[4] - f[3]) / (2 ** p - 1)
    print(f"\n## {h}: ngoai suy (p tu do k2-4 = {p})")
    all_d = []
    for ten, v in M.items():
        dl = [100 * (v - x) / x for x in (lo, hi)]
        all_d += dl
        print(f"- {ten}: F_inf = {v:.2f}; Delta_inf = {min(dl):+.2f} .. {max(dl):+.2f} %")
    # p tu do binh phuong toi thieu k1-4, chi mo ta
    best = min(((np.sum((np.polyval(np.polyfit(H[1:] ** q, f[1:], 1), H[1:] ** q) - f[1:]) ** 2), q)
                for q in np.arange(0.05, 3.0, 0.005)))[1]
    print(f"- (mo ta) p tu do k1-4 = {best:.3f}: F_inf = {fit(f, [1, 2, 3, 4], best):.2f}")
    e = [100 * (x - y) / y for x, y in zip(f, g)]
    a, b = min(all_d), max(all_d)
    mono = all(abs(e[k+1]) < abs(e[k]) for k in range(4))
    if mono and a >= -2 and b <= 2:
        pq = "CUNG GIOI HAN (trong 2 %)"
    elif b < -2 or a > 2 or (abs(e[4]) > 2 and abs(e[3]) - abs(e[4]) < 0.5):
        pq = "KHAC GIOI HAN"
    else:
        pq = "CHUA PHAN DINH" + ("; khong trai voi cung gioi han" if a <= 0 <= b and mono else "")
    print(f"- khoang Delta_inf = [{a:+.2f}; {b:+.2f}] %; |e| giam don dieu: {mono}; e_4 = {e[4]:+.2f} %")
    print(f"- PHAN QUYET: {pq}; |e_4| < 2 %: {abs(e[4]) < 2}")
    if not (ok[h] and ok["dg0"]):
        print("- CANH BAO: doi chung ma chua dat, phan quyet chua co hieu luc")
