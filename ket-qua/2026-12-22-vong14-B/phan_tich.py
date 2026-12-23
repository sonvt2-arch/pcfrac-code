"""Vong 14-B: bang theo GHI-TRUOC.md (ca hai muc Bo sung).  Chay: python3 -I phan_tich.py > bang.md"""
import glob, os, re
import numpy as np

D0 = os.path.dirname(os.path.abspath(__file__))
Gc, ell = 2.7, 0.01
SO = ["dg0", "quad", "cg1", "cg1nmax", "cg1nmean", "cg1l2", "cg1avg"]


def doc(tag):
    f = f"{D0}/A_{tag}.log"
    if not os.path.exists(f):
        return None
    dod, surf, st = {}, {}, {}
    txt = open(f, errors="replace").read()
    for s in txt.splitlines():
        if s.startswith("  DOD step"):
            dod[int(s.split()[2])] = {k: float(v) for k, v in re.findall(r"(\w+) = (\S+)", s)}
        elif s.startswith("  SURF step"):
            surf[int(s.split()[2])] = {k: float(v) for k, v in re.findall(r"([\w/]+) = (\S+)", s)}
        elif s.startswith("  step "):
            st[int(s.split()[1])] = ("SNES=" in s, float(re.search(r"u = (\S+)", s)[1]),
                                     float(re.search(r"F = +(\S+)", s)[1]))
    return dict(dod=dod, surf=surf, st=st, xong="PEAK LOAD" in txt)


def tong(c, k, buoc):
    return sum(c["dod"][n][k] for n in buoc)


def khep(c, buoc):
    W = abs(tong(c, "W1", buoc))
    return (max(abs(c["dod"][n]["rc"]) for n in buoc) / W, abs(tong(c, "rho", buoc)) / W)


def pq_khep(rc, rho):
    return "KHÉP" if rc < 1e-8 and rho <= 0.01 else "KHÔNG KHÉP" if rho > 0.05 else "MỘT PHẦN"


def surfing():
    print("## Surfing (cửa sổ bước 61–80; đơn vị Gc_eff, riêng D' theo Gc)\n")
    print("| cách lưu | h/ℓ | bước | J/Gc_eff | trôi J | Δx_t | E_s' | δ=D | δ_luu | δ_tách | α=A | G | J/G−1 | J−(E_s'−δ) | D'/Gc | hợp lệ | khép (cả ca) | max rc/W | Σρ/W | SNES | min D_luu | min A_d |")
    print("|" + "---|" * 22)
    kq = {}
    for so in ["dg0", "cg1nmax", "cg1nmean", "quad"]:
        for hl in (2, 4, 8, 16):
            c = doc(f"S14{'b' if so == 'cg1nmax' and hl > 2 else ''}_{so}_hl{hl}_n4")
            if c is None:
                continue
            N = max(c["dod"])
            allb = sorted(c["dod"])
            rc, rho = khep(c, allb)
            tail = (f"{pq_khep(rc, rho)} | {rc:.1e} | {rho:.1e} | {sum(c['st'][n][0] for n in c['st'])} | "
                    f"{min(c['dod'][n]['minDluu'] for n in allb):.1e} | {min(c['dod'][n]['minAd'] for n in allb):.1e} |")
            if N < 80:
                print(f"| {so} | 1/{hl} | {N} (chưa xong) |" + " – |" * 14 + f" {tail}")
                continue
            w = list(range(N - 19, N + 1))
            Ge = Gc * (1 + 1 / (2 * hl))
            J = np.array([c["surf"][n]["J/Gc"] * Gc for n in w])
            Jm = J.mean()
            troi = abs(np.polyfit(w, J, 1)[0] * 19) / Jm
            dx = c["surf"][N]["xt"] - c["surf"][N - 20]["xt"]
            q = dx * Ge
            es = (c["dod"][N]["Es"] - c["dod"][N - 20]["Es"]) / q
            d, dl, dt = (tong(c, k, w) / q for k in ("D", "Dluu", "Dtach"))
            al = (tong(c, "Au", w) + tong(c, "Ad", w)) / q
            G = (tong(c, "W1", w) - (c["dod"][N]["Eel"] - c["dod"][N - 20]["Eel"])) / q
            j = Jm / Ge
            ok = "có" if troi <= 0.02 and dx >= 0.03 else "KHÔNG"
            kq[so, hl] = dict(j=j, d=d, ok=ok, dG=d * Ge / Gc)
            print(f"| {so} | 1/{hl} | {N} | {j:.4f} | {100*troi:.2f} % | {dx:.4f} | {es:.3f} | {d:.4f} | {dl:.4f} | {dt:.1e} | "
                  f"{al:.3f} | {G:.3f} | {100*(j/G-1):+.1f} % | {j-(es-d):+.3f} | {d*Ge/Gc:.3f} | {ok} | {tail}")
    print("\n### Bậc theo h (hai lưới mịn nhất đã xong)\n")
    for so in ["dg0", "cg1nmax", "cg1nmean", "quad"]:
        hs = sorted(h for s, h in kq if s == so)
        ps = [f"1/{a}→1/{b}: {np.log2(abs(kq[so, a]['d'] / kq[so, b]['d'])):.2f}" for a, b in zip(hs, hs[1:])]
        if ps:
            p = np.log2(abs(kq[so, hs[-2]]["d"] / kq[so, hs[-1]]["d"]))
            pq = "KHÔNG GIẢM" if p < 0.3 else "GIẢM" if p >= 0.7 else "GIẢM CHẬM"
            print(f"- {so}: p = {'; '.join(ps)} → {pq}")


def hang(x):
    return np.argsort(np.argsort(x)).astype(float)


def spearman(a, b):
    return float(np.corrcoef(hang(a), hang(b))[0, 1])


def sent():
    for nx in (200, 400):
        C = {s: doc(f"T14_{s}_nx{nx}_n{1 if s == 'cg1' else 4}") for s in SO}
        # ca da qua dinh (F cuoi < 80 % F_max) dung duoc: moi so deu lay toi dinh
        C = {s: c for s, c in C.items() if c and c["st"] and (c["xong"] or
             abs(c["st"][max(c["st"])][2]) < 0.8 * max(abs(v[2]) for v in c["st"].values()))}
        print(f"\n## SENT nx{nx} (h/ℓ = 1/{nx // 100})\n")
        if len(C) < 7:
            print(f"Chưa đủ ca: {sorted(C)}")
            continue
        P = {s: max(c["st"], key=lambda n: abs(c["st"][n][2])) for s, c in C.items()}
        F = {s: C[s]["st"][P[s]][2] for s in C}
        us = min(C[s]["st"][P[s]][1] for s in C)
        hut = [1 - F[s] / F["dg0"] for s in SO]
        print(f"u* = {us:.4e} mm.  D, D_luu, D−A tính theo % công ngoài W1 tới cùng tải.\n")
        print("| cách lưu | F_max | hụt so dg0 | u đỉnh | ΣD(u*) | ΣD_luu(u*) | Σ(D−A)(u*) | ΣD tại đỉnh | Σ(D−A) tại đỉnh | khép tại đỉnh | max rc/W | Σρ/W |")
        print("|" + "---|" * 12)
        val = {k: [] for k in ("D(u*)", "Dluu(u*)", "D−A(u*)", "D đỉnh", "D−A đỉnh")}
        for s in SO:
            c = C[s]
            b1 = [n for n in sorted(c["dod"]) if c["st"][n][1] <= us * (1 + 1e-9)]
            b2 = [n for n in sorted(c["dod"]) if n <= P[s]]
            row = []
            for b, ks in ((b1, ("D", "Dluu", "DA")), (b2, ("D", "DA"))):
                W = tong(c, "W1", b)
                for k in ks:
                    v = tong(c, "D", b) - tong(c, "Au", b) - tong(c, "Ad", b) if k == "DA" else tong(c, k, b)
                    row.append((v, 100 * v / W))
            for k, (v, _) in zip(val, row):
                val[k].append(v)
            rc, rho = khep(c, b2)
            print(f"| {s} | {F[s]:.2f} | {100*hut[SO.index(s)]:+.2f} % | {c['st'][P[s]][1]:.4e} | "
                  + " | ".join(f"{v:.4e} ({p:+.2f} %)" for v, p in row)
                  + f" | {pq_khep(rc, rho)} | {rc:.1e} | {rho:.1e} |")
        print()
        for k, v in val.items():
            r = spearman(v, hut)
            print(f"- Spearman(Σ{k}, hụt tải) = {r:+.3f}")


surfing()
sent()
