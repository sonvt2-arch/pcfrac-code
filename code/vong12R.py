"""Vong 12-R: hau xu ly (khong chay moi).  N7: so moi so do voi F_inf (Richardson), Richardson
rieng tung so do + hieu chinh Gc hieu dung; N12: W_d/(Gc dGamma); N10: chi phi tu log.
Tieu chi: ket-qua/2026-12-10-vong12-R/GHI-TRUOC.md.   python code/vong12R.py"""
import glob, os, re, datetime as dt
import numpy as np

G = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "ket-qua")
A, D = f"{G}/2026-11-17-vong11-A", f"{G}/2026-11-24-vong11-D"
GC, ELL, LIG = 2.7, 0.01, 0.5
HL = {200: 0.5, 400: 0.25, 800: 0.125}
RUN = {  # (thu muc, tag) theo so do, luoi
    "dg0": {200: (A, "KB_dg0_geo_n1"), 400: (A, "KB_dg0_geo_nx400_n1"), 800: (A, "KM_dg0_geo_nx800_n4")},
    "quad": {200: (D, "KD_quad_geo_n1"), 400: (D, "KD_quad_geo_nx400_n1"), 800: (D, "KD_quad_geo_nx800_n4")},
    "cg1nmax": {200: (A, "KB_cg1nmax_geo_n1"), 400: (A, "KB_cg1nmax_geo_nx400_n1"), 800: (A, "KM_cg1nmax_geo_nx800_n4")},
    "cg1nmean": {200: (A, "KB_cg1nmean_geo_n1"), 400: (A, "KB_cg1nmean_geo_nx400_n1"), 800: (A, "KM_cg1nmean_geo_nx800_n4")},
    "cg1avg": {200: (A, "KB_cg1avg_geo_n1"), 400: (A, "KB_cg1avg_geo_nx400_n1"), 800: (D, "KD_cg1avg_geo_nx800_n4")},
    "cg1l2": {200: (A, "KB_cg1l2_geo_n1"), 400: (A, "KB_cg1l2_geo_nx400_n1"), 800: (D, "KD_cg1l2_geo_nx800_n4")},
    "cg1": {200: (A, "KB_cg1_geo_n1"), 400: (A, "KB_cg1_geo_nx400_n1"), 800: (D, "KE_cg1_geo_nx800_n4")},
    "cg1ng": {200: (D, "KD_cg1ng_geo_n1"), 400: (D, "KD_cg1ng_geo_nx400_n1")},
    "dg1nut": {200: (D, "KF_dg1nut_geo_n1"), 400: (D, "KF_dg1nut_geo_nx400_n1")},
    "cg1nmax_xtip": {200: (D, "KG_xtip_geo_n1"), 400: (D, "KG_xtip_geo_nx400_n1")},
}
FINF_REF, GCI_REF = 701.32, 2.69


def richardson(f):
    f1, f2, f3 = f
    if np.sign(f1 - f2) != np.sign(f2 - f3) or f2 == f3:
        return dict(ok=False, Finf=f3, U=abs(f3 - f2) / abs(f3) * 100, p=np.nan, Fs=np.nan)
    p = np.log((f1 - f2) / (f2 - f3)) / np.log(2)
    if p <= 0:   # chuoi phan ky (|f2-f3| >= |f1-f2|): Richardson khong ap dung (bo sung sau ghi truoc, xem KET-QUA)
        return dict(ok=False, Finf=f3, U=abs(f3 - f2) / abs(f3) * 100, p=p, Fs=np.nan)
    Fs = 1.25 if 0.5 < p < 4 else 3.0
    return dict(ok=True, p=p, Finf=f3 + (f3 - f2) / (2 ** p - 1), U=Fs * abs(f3 - f2) / abs(f3) / (2 ** p - 1) * 100, Fs=Fs)


# tu kiem Richardson: f = 700 + 50 h, h = 1, 1/2, 1/4 -> p = 1, Finf = 700
_r = richardson([750, 725, 712.5]); assert _r["ok"] and abs(_r["p"] - 1) < 1e-12 and abs(_r["Finf"] - 700) < 1e-9
assert not richardson([638.44, 632.49, 644.04])["ok"] and not richardson([700, 690, 670])["ok"]
# tai lap so phan-tich-H
_r = richardson([768.10, 733.41, 716.74]); assert abs(_r["Finf"] - FINF_REF) < 0.01 and abs(_r["p"] - 1.057) < 1e-3 and abs(_r["U"] - GCI_REF) < 0.01


def nhan(e):
    a = abs(e); return "KHỚP" if a < 2 else ("TRUNG GIAN" if a < 5 else "LỆCH")


def doc_tai(d, t):
    f = f"{d}/loaddisp_{t}.txt"
    if os.path.exists(f):
        L = np.loadtxt(f, comments="#"); return L, True
    B = np.loadtxt(glob.glob(f"{d}/B_{t}/*_buoc.txt")[0], comments="#")
    return B[:, [1, 2]], False   # chi u, F (chay chua xong)


def doc_log(d, t):
    s = open(f"{d}/A_{t}.log", errors="replace").read().splitlines()
    t0, dur, cpu, steps, bad = None, 0.0, [], set(), {}
    for x in s:
        m = re.match(r"=== CHANG \d+ (\S+Z)", x)
        if m: t0 = dt.datetime.fromisoformat(m.group(1).replace("Z", "+00:00"))
        m = re.match(r"=== MAY: .*;\s+(.*)", x)
        if m: cpu.append(m.group(1).strip())
        m = re.match(r"=== EXIT=\S+ (\S+Z)", x)
        if m and t0 is not None:
            dur += (dt.datetime.fromisoformat(m.group(1).replace("Z", "+00:00")) - t0).total_seconds(); t0 = None
        m = re.match(r"\s+step\s+(\d+)\s+u = (\S+).*stagg = (\d+)(.*)", x)
        if m:
            k = int(m.group(1)); steps.add(k); bad[k] = "SNES=-" in m.group(4)
    mem = [x for x in s if re.search(r"RSS|MiB|\bMB\b|\bGB\b|maxrss", x)]
    assert dur > 0 and steps, t
    return dict(dur=dur, nstep=len(steps), bad=sum(bad.values()), cpu=sorted(set(cpu)), mem=mem)


R = {}
for s, m in RUN.items():
    for nx, (d, t) in m.items():
        L, xong = doc_tai(d, t)
        u, F = L[:, 0], L[:, 1]; ip = int(np.argmax(F)); Fm = F[ip]
        dinh = xong and F[-1] < 0.8 * Fm      # da qua dinh
        r = dict(Fm=Fm, dinh=dinh, up=u[ip], tag=t)
        if xong:
            assert L.shape[1] == 5
            W = np.sum(np.diff(u) * (F[1:] + F[:-1]) / 2); Wd = W - 0.5 * F[-1] * u[-1]; dG = L[-1, 3]
            r.update(W=W, Wd=Wd, dG=dG, eta=Wd / (GC * dG), etal=Wd / (GC * LIG), Fend=F[-1] / Fm,
                     its=np.sum(L[:ip + 1, 4]), itb=np.mean(L[:ip + 1, 4]))
        r.update(doc_log(d, t)); r["spb"] = r["dur"] / r["nstep"]
        R[s, nx] = r

assert abs(R["dg0", 200]["Fm"] - 768.10) < 0.01 and abs(R["dg0", 800]["Fm"] - 716.74) < 0.01
assert abs(R["dg0", 200]["eta"] - 1.098) < 2e-3 and abs(R["dg0", 400]["eta"] - 1.179) < 2e-3   # khop 11-J
assert abs(R["dg0", 200]["itb"] - 7.83) < 0.01                                                   # khop 12-K
assert not R["cg1", 800]["dinh"]

out = ["# Bảng thô vòng 12-R (sinh bởi code/vong12R.py)\n"]
fac = {nx: np.sqrt(1 + HL[nx] / 2) for nx in HL}
# ---- N7
rc_ref = richardson([R["dg0", n]["Fm"] / fac[n] for n in (200, 400, 800)]); FINF_C = rc_ref["Finf"]; GCI_C = rc_ref["U"]
out += ["## N7-a  e_∞ = (F_max − F_∞,ref)/F_∞,ref (%), F_∞,ref = 701,32; e_DG0 so DG0 cùng lưới; e_c hiệu chỉnh Gc",
        f"F_∞,c,ref (DG0 hiệu chỉnh) = {FINF_C:.2f} (p = {rc_ref['p']:.3f}, GCI = {GCI_C:.2f} %, {'Richardson' if rc_ref['ok'] else 'KHÔNG đơn điệu: f3 ± |f3−f2|'})\n",
        "| sơ đồ | lưới | F_max | e_∞ % | nhãn e_∞ | ≤GCI_ref? | e_DG0 % | nhãn e_DG0 | đổi? | F_c | e_c % | nhãn e_c |", "|---|---|---|---|---|---|---|---|---|---|---|---|"]
doi = []; KQ7 = {}
for s in RUN:
    for nx in sorted(RUN[s]):
        r = R[s, nx]; F = r["Fm"]; ghi = "" if r["dinh"] else " (cận dưới, chưa tới đỉnh)"
        e = 100 * (F - FINF_REF) / FINF_REF; e0 = 100 * (F - R["dg0", nx]["Fm"]) / R["dg0", nx]["Fm"]
        Fc = F / fac[nx]; ec = 100 * (Fc - FINF_C) / FINF_C
        n1, n0, nc = nhan(e), nhan(e0), nhan(ec)
        if not r["dinh"]: n1 = n0 = nc = "—"
        dd = (n1 != n0) and r["dinh"] and s != "dg0"
        if dd: doi.append((s, nx, n0, n1))
        out.append(f"| {s} | nx{nx} | {F:.2f}{ghi} | {e:+.2f} | {n1} | {'có' if abs(e) <= GCI_REF else 'không'} | {e0:+.2f} | {n0} | {'**ĐỔI**' if dd else ''} | {Fc:.2f} | {ec:+.2f} | {nc} |")
out += ["\n## N7-b  Richardson riêng từng sơ đồ (3 lưới đủ đỉnh), thô và hiệu chỉnh Gc",
        "| sơ đồ | F 200/400/800 | p | F_∞,s | GCI % | e_∞∞ % (so 701,32) | nhãn | phân biệt được với DG0? | p_c | F_∞,c,s | GCI_c % | e_∞∞,c % | nhãn c |",
        "|---|---|---|---|---|---|---|---|---|---|---|---|---|"]
for s in RUN:
    if not all((s, n) in R and R[s, n]["dinh"] for n in (200, 400, 800)):
        continue
    f = [R[s, n]["Fm"] for n in (200, 400, 800)]; rr = richardson(f); rc = richardson([f[i] / fac[n] for i, n in enumerate((200, 400, 800))])
    e = 100 * (rr["Finf"] - FINF_REF) / FINF_REF; ec = 100 * (rc["Finf"] - FINF_C) / FINF_C
    pb = abs(rr["Finf"] - FINF_REF) > (rr["U"] * rr["Finf"] + GCI_REF * FINF_REF) / 100
    KQ7[s] = (rr, e, pb, rc, ec)
    tt = lambda x: f"{x['p']:.3f}" if x["ok"] else ("không đơn điệu" if np.isnan(x["p"]) else f"phân kỳ (p={x['p']:.2f})")
    out.append(f"| {s} | {f[0]:.2f}/{f[1]:.2f}/{f[2]:.2f} | {tt(rr)} | {rr['Finf']:.2f}{'' if rr['ok'] else ' (=f3)'} | {rr['U']:.2f} | {e:+.2f} | {nhan(e)} | "
               f"{'CÓ' if pb else 'không'} | {tt(rc)} | {rc['Finf']:.2f}{'' if rc['ok'] else ' (=f3)'} | {rc['U']:.2f} | {ec:+.2f} | {nhan(ec)} |")
out.append("\nNhãn đổi (e_DG0 cùng lưới → e_∞): " + ("; ".join(f"{s} nx{n}: {a} → {b}" for s, n, a, b in doi) or "không có"))
# ---- N12
out += ["\n## N12  Cân bằng năng lượng", "| sơ đồ | lưới | F_cuối/F_max | W_d (N) | ΔΓ (mm) | η = W_d/(Gc ΔΓ) | 1+h/2ℓ | η_lig = W_d/(Gc L) | ΔΓ/L | η gần |",
        "|---|---|---|---|---|---|---|---|---|---|"]
for s in RUN:
    for nx in sorted(RUN[s]):
        r = R[s, nx]
        if "eta" not in r:
            out.append(f"| {s} | nx{nx} | chưa xong | — | — | — | {1+HL[nx]/2:.4f} | — | — | — |"); continue
        g = 1 + HL[nx] / 2; gan = "1" if abs(r["eta"] - 1) < abs(r["eta"] - g) else "1+h/2ℓ"
        out.append(f"| {s} | nx{nx} | {r['Fend']:.3f}{' (chưa đứt)' if r['Fend'] > 0.25 else ''} | {r['Wd']:.4f} | {r['dG']:.4f} | {r['eta']:.3f} | {g:.4f} | {r['etal']:.3f} | {r['dG']/LIG:.3f} | {gan} |")
ed = [R["dg0", n]["eta"] for n in (200, 400, 800)]
k12 = "NHẤT QUÁN" if all(abs(x - 1) <= 0.15 for x in ed) else ("KHÔNG NHẤT QUÁN" if any(abs(x - 1) > 0.25 for x in ed) else "LẪN")
out.append(f"\n**N12 DG0 theo ngưỡng ghi trước: {k12}** (η = {ed[0]:.3f}/{ed[1]:.3f}/{ed[2]:.3f}).")
# ---- N10
out += ["\n## N10  Chi phí (tới đỉnh: vòng staggered; cả chạy: thời gian tường)",
        "| sơ đồ | lưới | vòng tới đỉnh | vòng/bước | ×DG0 | s/bước | ×DG0 | bước SNES thất bại / tổng | CPU |", "|---|---|---|---|---|---|---|---|---|"]
k10 = True
for s in RUN:
    for nx in sorted(RUN[s]):
        r = R[s, nx]; r0 = R["dg0", nx]
        if "itb" in r:
            q = r["itb"] / r0["itb"]; k10 &= abs(q - 1) <= 0.2; a = f"{r['its']:.0f} | {r['itb']:.2f} | {q:.2f}"
        else:
            a = "chưa tới đỉnh | — | —"
        out.append(f"| {s} | nx{nx} | {a} | {r['spb']:.1f} | {r['spb']/r0['spb']:.2f} | {r['bad']}/{r['nstep']} | {', '.join(r['cpu'])} |")
mem = sum(len(r["mem"]) for r in R.values())
out.append(f"\nDòng bộ nhớ (RSS/MB/GB) trong log: {mem}.  **N10 theo ngưỡng ghi trước: {'TƯƠNG ĐƯƠNG' if k10 else 'KHÔNG tương đương'}** (vòng/bước trong ±20 % DG0 ở mọi lưới).")
open(f"{G}/2026-12-10-vong12-R/bang.md", "w").write("\n".join(out) + "\n")
print("\n".join(out))
