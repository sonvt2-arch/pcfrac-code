"""Vong 12-N: phan tich so-lieu.json -> bang + phan quyet (nguong ghi truoc)."""
import json, sys
import numpy as np
D = json.load(open(sys.argv[1]))
S = ["dg0", "quad", "cg1", "cg1nmax", "cg1nmean", "cg1l2", "cg1avg", "dg1nut"]
FMAX = {"dg0": 768.10, "cg1": 739.42, "cg1l2": 738.03, "cg1avg": 782.44, "cg1nmax": 638.44,
        "cg1nmean": 714.08, "quad": 743.26, "dg1nut": 706.83}


def p_fit(rows, key, s):
    r = [x for x in rows if x["nx"] in (200, 400, 800)]
    if len(r) < 3:
        return float("nan")
    h = np.array([x["h"] for x in r]); e = np.abs([x["schemes"][s][key] for x in r])
    return float(np.polyfit(np.log(h), np.log(e), 1)[0])


def bac(p):
    return "bậc 2" if p >= 1.8 else ("bậc 1" if p >= 0.8 else "dưới bậc 1")


def rank(a):
    return np.argsort(np.argsort(a)).astype(float)


def spear(a, b):
    return float(np.corrcoef(rank(np.asarray(a)), rank(np.asarray(b)))[0, 1])


out = []
for F, keys in (("T1", ["L2", "Linf", "L1", "e_int", "e_star"]), ("T2", ["e_int", "L1", "e_star", "L2_far", "Linf_far"])):
    rows = D[F]
    nxs = [r["nx"] for r in rows]
    out.append(f"\n### {F}\n")
    for k in keys:
        out.append(f"\n**{k}** (tương đối; p = độ dốc 200/400/800)\n")
        out.append("| sơ đồ | " + " | ".join(f"nx{n}" for n in nxs) + " | p |" + (" bậc (L2) |" if (F == "T1" and k == "L2") else ""))
        out.append("|---" * (len(nxs) + 2 + (1 if (F == "T1" and k == "L2") else 0)) + "|")
        for s in S:
            v = [r["schemes"][s][k] for r in rows]
            p = p_fit(rows, k, s)
            line = f"| {s} | " + " | ".join(f"{x:+.3e}" for x in v) + f" | {p:.2f} |"
            if F == "T1" and k == "L2":
                line += f" {bac(p)} |"
            out.append(line)
r200 = [r for r in D["T2"] if r["nx"] == 200][0]["schemes"]
e = np.array([r200[s]["e_int"] for s in S]); f = np.array([FMAX[s] for s in S])
rho = spear(e, -f); rho_abs = spear(np.abs(e), -f)
v = lambda x: "KHỚP" if x >= 0.8 else ("KHÔNG KHỚP" if x < 0.5 else "LẪN")
out.append("\n### T2 thứ tự (nx200)\n")
out.append("| sơ đồ | e_∫ nx200 | hạng e_∫ (giảm) | F_max nx200 | hạng F_max (tăng) |")
out.append("|---|---|---|---|---|")
re_, rf = rank(-e), rank(f)
for i, s in enumerate(S):
    out.append(f"| {s} | {e[i]:+.4f} | {int(re_[i])+1} | {FMAX[s]:.2f} | {int(rf[i])+1} |")
out.append(f"\nρ_s(e_∫, −F_max) = **{rho:+.3f}** → **{v(rho)}**; phụ ρ_s(|e_∫|, −F_max) = {rho_abs:+.3f} → {v(rho_abs)}")
r800 = [r for r in D["T2"] if r["nx"] == 800][0]["schemes"]
out.append("\n### T2 độ lớn nx800 và R1*\n")
for s in S:
    a = abs(r800[s]["e_int"])
    out.append(f"- {s}: e_∫ = {r800[s]['e_int']:+.4f} → " + ("đúng" if a < 0.02 else ("lệch" if a > 0.05 else "lẫn")))
cm = [(r["nx"], r["schemes"]["cg1nmax"]["e_int"], r["schemes"]["cg1nmax"]["e_star"]) for r in D["T2"]]
ok = all(a > 0 and b > 0 for _, a, b in cm)
out.append(f"\nR1* (cg1nmax e_∫>0 và e_*>0 mọi nx): **{'GIỮ' if ok else 'KHÔNG GIỮ'}** {cm}")
print("\n".join(out))
