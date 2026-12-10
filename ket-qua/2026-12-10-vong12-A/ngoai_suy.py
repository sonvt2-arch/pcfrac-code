#!/usr/bin/env python3
"""Vong 12-A (i): ngoai suy Richardson / hoi quy luy thua / mo hinh log cho e(h). Quy tac: GHI-TRUOC.md."""
import numpy as np

FD = np.array([768.10, 733.41, 716.74]); FINF = 701.32
S = {"cg1nmax": np.array([638.44, 632.49, 644.04]), "cg1nmean": np.array([714.08, 694.34, 691.33]),
     "dg1nut": np.array([706.83, 691.48])}
H = np.array([1/200, 1/400, 1/800])


def rich3(f):
    d1, d2 = f[0]-f[1], f[1]-f[2]
    if d1*d2 <= 0:
        return None, "khong don dieu"
    p = np.log(d1/d2)/np.log(2)
    if not 0.5 <= p <= 4:
        return (p,), f"p = {p:.3f} ngoai [0,5; 4]"
    e0 = f[2] + (f[2]-f[1])/(2**p-1)
    return (p, e0, 1.25*abs(f[2]-f[1])/(2**p-1)), "ok"


def phan(e0):
    return "tien ve 0" if abs(e0) < 2 else ("khong tien ve 0" if abs(e0) > 5 else "lan")


def mo_ta(e, h):
    out = []
    d1, d2 = e[0]-e[1], e[1]-e[2]
    if d1*d2 > 0:
        p = np.log(d1/d2)/np.log(2)
        a = e[2] + (e[2]-e[1])/(2**p-1)
        out.append(f"luy thua (3 diem, khop dung) p = {p:.2f}, e0 = {a:+.2f}")
    else:
        out.append("luy thua: khong don dieu")
    b, a = np.polyfit(np.log2(h), e, 1)
    hs = 2**(-a/b) if b != 0 else np.nan
    out.append(f"log: e = {a:+.2f} + {b:+.3f}*log2(h) (moi lan chia doi h: {-b:+.2f} diem); e = 0 tai h* = 1/{1/hs:.0f}")
    return "; ".join(out)


print("| dai luong | tham chieu | e (nx200/400/800, %) | p | e(0) % | GCI % | phan quyet | mo ta (khong vao phan quyet) |")
print("|---|---|---|---|---|---|---|---|")
for ten in ("cg1nmax", "cg1nmean"):
    F = S[ten]
    for ref, R in (("DG0 cung luoi", FD), ("F_inf 701,32", FINF)):
        e = 100*(F-R)/R
        r, msg = rich3(e)
        es = " / ".join(f"{x:+.2f}" for x in e)
        if msg == "ok":
            p, e0, g = r
            print(f"| {ten} | {ref} | {es} | {p:.3f} | {e0:+.2f} | {g:.2f} | {phan(e0)} | {mo_ta(e, H)} |")
        else:
            pp = f"{r[0]:.3f}" if r else "—"
            print(f"| {ten} | {ref} | {es} | {pp} | — | — | chua xac dinh tu 3 luoi ({msg}) | {mo_ta(e, H)} |")
    r, msg = rich3(F)
    if msg == "ok":
        p, F0, g = r
        print(f"| {ten} F_max | — | {' / '.join(f'{x:.2f}' for x in F)} N/mm | {p:.3f} | F_inf = {F0:.2f} | {100*g/F[2]:.2f} | e(F_inf so 701,32) = {100*(F0-FINF)/FINF:+.2f} % | |")
    else:
        print(f"| {ten} F_max | — | {' / '.join(f'{x:.2f}' for x in F)} N/mm | — | — | — | Richardson khong ap dung ({msg}) | |")
print()
print("dg1nut (2 luoi, bac gia dinh; chi bao):")
F = S["dg1nut"]
for ref, R in (("DG0 cung luoi", FD[:2]), ("F_inf 701,32", FINF)):
    e = 100*(F-R)/R
    for p in (1, 2):
        e0 = e[1] + (e[1]-e[0])/(2**p-1)
        print(f"  {ref}: e = {e[0]:+.2f} / {e[1]:+.2f} %; p = {p}: e(0) = {e0:+.2f} %, GCI = {3*abs(e[1]-e[0])/(2**p-1):.2f} %")
    for p in (1, 2):
        F0 = F[1] + (F[1]-F[0])/(2**p-1)
        print(f"    F_max p = {p}: F_inf = {F0:.2f} N/mm (so 701,32: {100*(F0-FINF)/FINF:+.2f} %)")
