"""Vong 12-G: phan tich theo GHI-TRUOC.md (cua so buoc 61-80)."""
import re, sys, numpy as np
D = "ket-qua/2026-11-24-vong11-D"
Gc, ell = 2.7, 0.01
pat = re.compile(r"SURF step\s+(\d+)\s+xc = (\S+)\s+xt = (\S+).*?J = (\S+).*?J2/Gc = (\S+).*?Gs = (\S+)")
def doc(tag):
    rows = {}
    for line in open(f"{D}/A_{tag}.log"):
        m = pat.search(line)
        if m:
            rows[int(m[1])] = [float(x) for x in m.groups()[1:]]
    return rows
print("| so do | luoi | buoc | J^/Gc | J^/Gc_eff | e | doc*19/J^ | dxt(60-80) | J2/J | dGs/dxt/Gc_eff | xc-xt | phan quyet |")
print("|---|---|---|---|---|---|---|---|---|---|---|---|")
for s in ("dg0", "cg1nmax", "cg1nmean", "quad"):
    for nx, nh in ((200, 1), (400, 4)):
        tag = f"KS12_{s}_nx{nx}_n{nh}"
        try: r = doc(tag)
        except OSError: print(f"| {s} | {nx} | thieu log |"); continue
        n = max(r) if r else 0
        if n < 80: print(f"| {s} | {nx} | {n} | chua xong |"); continue
        Gce = Gc * (1 + (1/nx) / (2*ell))
        st = np.arange(61, 81); J = np.array([r[k][2] for k in st]); J2 = np.array([r[k][3]*Gc for k in st])
        xt = np.array([r[k][1] for k in st]); xc = np.array([r[k][0] for k in st]); Gs = np.array([r[k][4] for k in st])
        Jh = J.mean(); e = Jh/Gce - 1
        drift = abs(np.polyfit(st, J, 1)[0]*19)/Jh; dxt = r[80][1] - r[60][1]
        ok = drift <= 0.02 and dxt >= 0.03
        rate = np.polyfit(xt, Gs, 1)[0]/Gce if np.ptp(xt) > 0 else float("nan")
        v = ("khong dung" if not ok else "DUNG" if abs(e) < 0.02 else "SAI" if abs(e) > 0.05 else "LAN")
        print(f"| {s} | {nx} | 80 | {Jh/Gc:.4f} | {Jh/Gce:.4f} | {100*e:+.2f} % | {100*drift:.2f} % | {dxt:.4f} | "
              f"{(J2/J).mean():.4f} | {rate:.3f} | {(xc-xt).mean():+.4f} | {v} |")
