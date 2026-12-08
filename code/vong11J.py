"""Vong 11-J: hau xu ly (khong chay moi). #1: I_H (hop R) tai buoc tien dinh co dinh
so voi F_max, 7 cach luu, khe hinh hoc nx200/nx400.  #14: K0, u khoi phat (delta 0,10),
nang luong nut.  Dinh nghia: ket-qua/2026-12-08-vong11-J/GHI-TRUOC.md.
    python code/vong11J.py   (ghi ket-qua/2026-12-08-vong11-J/bang.md)"""
import glob, os, re
import numpy as np

G = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "ket-qua")
TAGS = ["dg0", "cg1", "cg1l2", "cg1avg", "cg1nmax", "cg1nmean", "quad"]
FT = 3.5


def ten(tag, nx):
    s = f"{tag}_geo{'_nx400' if nx == 400 else ''}_n1"
    return (f"{G}/2026-11-24-vong11-D", "KD_" + s) if tag == "quad" else (f"{G}/2026-11-17-vong11-A", "KB_" + s)


def doc(tag, nx):
    d, s = ten(tag, nx)
    B = np.loadtxt(glob.glob(f"{d}/B_{s}/*_buoc.txt")[0], comments="#")
    L = np.loadtxt(f"{d}/loaddisp_{s}.txt", comments="#")
    wc = float(re.search(r"w_c = 2Gc/ft = ([\d.e+-]+)", open(f"{d}/A_{s}.log").read()).group(1))
    assert np.allclose(B[:len(L), 1], L[:len(B), 0], rtol=1e-6), s   # cung luoi buoc u
    assert np.allclose(B[:len(L), 2], L[:len(B), 1], rtol=1e-5, atol=1e-5), s   # cung F
    return B, L, wc * FT / 2


def rank(x):
    return np.argsort(np.argsort(x)) + 1


def spear(a, b):
    ra, rb = rank(np.asarray(a)), rank(np.asarray(b)); n = len(a)
    return 1 - 6 * np.sum((ra - rb) ** 2) / (n * (n * n - 1))


# tu kiem nho
assert spear([1, 2, 3, 4], [10, 20, 30, 40]) == 1 and spear([1, 2, 3, 4], [4, 3, 2, 1]) == -1
_u = np.linspace(1e-5, 1e-3, 100); _F = 2e3 * _u * (1 - (_u / 1e-3) ** 4)


def chiso(u, F):
    ip = int(np.argmax(F)); Fm = F[ip]
    m = (F <= 0.3 * Fm) & (np.arange(len(F)) < ip)
    K0 = np.sum(u[m] * F[m]) / np.sum(u[m] ** 2)
    dl = 1 - F[:ip + 1] / (K0 * u[:ip + 1])
    j = np.nonzero(dl >= 0.10)[0]
    ukp = np.nan
    if len(j) and j[0] > 0:
        a, b = j[0] - 1, j[0]
        ukp = u[a] + (0.10 - dl[a]) * (u[b] - u[a]) / (dl[b] - dl[a])
    du = np.diff(u)
    W = np.sum(du * (F[1:] + F[:-1]) / 2)
    return dict(dpk=dl[-1], Fm=Fm, up=u[ip], K0=K0, ukp=ukp, W=W, Wlo=np.sum(du * np.minimum(F[1:], F[:-1])),
                Whi=np.sum(du * np.maximum(F[1:], F[:-1])), Wd=W - 0.5 * F[-1] * u[-1], Fend=F[-1] / Fm)


_c = chiso(_u, _F)
assert abs(_c["K0"] / 2e3 - 1) < 1e-3 and abs((1 - (_c["ukp"] / 1e-3) ** 4) - 0.9) < 2e-3   # delta=0,10 tai (u/um)^4=0,1
assert _c["Wlo"] <= _c["W"] <= _c["Whi"]

out = []; KL = {}
for nx in (200, 400):
    D = {t: doc(t, nx) for t in TAGS}
    B0 = D["dg0"][0]; ip0 = int(np.argmax(B0[:, 2]))
    iref = int(np.nonzero(B0[:ip0 + 1, 2] >= 0.9 * B0[ip0, 2])[0][0]); uref = B0[iref, 1]
    C = {t: chiso(D[t][1][:, 0], D[t][1][:, 1]) for t in TAGS}
    upmin = min(C[t]["up"] for t in TAGS)
    doi = upmin <= uref
    udec = 0.9 * upmin if doi else uref

    def at(t, u, col, buoc=True):
        B = D[t][0]; i = int(np.argmin(np.abs(B[:, 1] - u)))
        if abs(B[i, 1] - u) > 1.01e-5:      # chay da dung truoc u (sau vo)
            assert not buoc, (t, u, B[i, 1]); return np.nan
        return B[i, col]

    def atL(t, u, col):
        L = D[t][1]; return L[int(np.argmin(np.abs(L[:, 0] - u))), col]

    Fm = np.array([C[t]["Fm"] for t in TAGS])
    IH = np.array([at(t, udec, 6) + at(t, udec, 7) for t in TAGS])
    IHr = np.array([at(t, uref, 6, False) + at(t, uref, 7, False) for t in TAGS])
    dG = np.array([atL(t, udec, 3) for t in TAGS]); dm = np.array([atL(t, udec, 2) for t in TAGS])
    rho = spear(-IH, Fm); rr = spear(-IHr, Fm) if np.all(np.isfinite(IHr)) else np.nan; rg = spear(-dG, Fm); rd = spear(-dm, Fm)
    ukp = np.array([C[t]["ukp"] for t in TAGS])
    rk = spear(ukp, Fm) if np.all(np.isfinite(ukp)) else np.nan
    KL[nx] = (rho, rk)
    out += [f"\n## nx{nx}  (F_max DG0 = {B0[ip0,2]:.2f} tại u = {B0[ip0,1]:.4e}; u_ref (0,9 F_max DG0) = {uref:.4e}; "
            f"min u_đỉnh = {upmin:.4e} → {'ĐỔI sang u_ref′ = 0,9·min u_đỉnh = %.4e' % udec if doi else 'giữ u_ref'})\n",
            "| cách lưu | F_max | u_đỉnh | I_H (u quyết) | hạng I_H↓ | hạng F_max↑ | ΔΓ (u quyết) | d_max (u quyết) | I_H (u_ref) |",
            "|---|---|---|---|---|---|---|---|---|"]
    rH, rF = rank(-IH), rank(Fm)
    for k, t in enumerate(TAGS):
        out.append(f"| {t} | {Fm[k]:.2f} | {C[t]['up']:.4e} | {IH[k]:.4e} | {rH[k]} | {rF[k]} | {dG[k]:.3e} | {dm[k]:.3f} | {IHr[k]:.4e} |")
    out.append(f"\nρ(−I_H, F_max) tại u quyết = **{rho:+.3f}** (cùng hạng {int(np.sum(rH == rF))}/7); tham khảo tại u_ref = {rr:+.3f}; "
               f"ρ(−ΔΓ, F_max) = {rg:+.3f}; ρ(−d_max, F_max) = {rd:+.3f}\n")
    out += ["| cách lưu | Gc | K0 (N/mm²) | K0/K0_DG0 −1 (%) | δ tại đỉnh | u_kp (δ 0,10) | u_kp/u_đỉnh | W (N) [dưới; trên] | W_d | ΔΓ_cuối (mm) | η = W_d/(Gc ΔΓ) | η_lig | F_cuối/F_max |",
            "|---|---|---|---|---|---|---|---|---|---|---|---|---|"]
    for t in TAGS:
        c = C[t]; Gc = D[t][2]; dGe = D[t][1][-1, 3]
        out.append(f"| {t} | {Gc:.3f} | {c['K0']:.1f} | {100*(c['K0']/C['dg0']['K0']-1):+.3f} | {c['dpk']:.4f} | {c['ukp']:.4e} | {c['ukp']/c['up']:.3f} | "
                   f"{c['W']:.4f} [{c['Wlo']:.4f}; {c['Whi']:.4f}] | {c['Wd']:.4f} | {dGe:.4f} | {c['Wd']/(Gc*dGe):.3f} | {c['Wd']/(Gc*0.5):.3f} | {c['Fend']:.3f} |")
    out.append(f"\nρ_kp = Spearman(u_kp, F_max) = **{rk:+.3f}**\n")


def lop(r):
    if not np.isfinite(r):
        return "không xác định (δ chưa tới 0,10 trước đỉnh)"
    return "khớp" if r >= 0.8 else ("không khớp" if r <= 0.5 else "lẫn")


k1 = "KHỚP" if all(KL[n][0] >= 0.8 for n in KL) else ("KHÔNG KHỚP" if all(KL[n][0] <= 0.5 for n in KL) else "LẪN")
out.append(f"\n**#1 theo ngưỡng ghi trước: {k1}** (nx200 {KL[200][0]:+.3f} {lop(KL[200][0])}; nx400 {KL[400][0]:+.3f} {lop(KL[400][0])}).  "
           f"**#14 ρ_kp:** nx200 {KL[200][1]:+.3f} {lop(KL[200][1])}; nx400 {KL[400][1]:+.3f} {lop(KL[400][1])}.")
open(f"{G}/2026-12-08-vong11-J/bang.md", "w").write("# Bảng thô vòng 11-J (sinh bởi code/vong11J.py)\n" + "\n".join(out) + "\n")
print("\n".join(out))
