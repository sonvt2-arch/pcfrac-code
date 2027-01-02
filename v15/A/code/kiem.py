"""TC1, TC2: dao ham va can bang nang luong tren luoi deu nho."""
import numpy as np, csv
from pf2d_a import PFA, GOC
rng = np.random.default_rng(1)
def mo(cach, nq, **k):
    X = np.linspace(0, 1, 21); Y = np.linspace(0, .5, 11)
    return PFA(X, Y, .5, 1., .3, 1e-3, .1, cach, nq=nq, **k)
R = []
def E(s, u, d): s.u = u; return s.Eel(d) + s.Es(d)
for cach in ('nmean', 'l2', 'lump', 'nmax'):
    for nq in (0, 2 if cach == 'l2' else 1):
        s = mo(cach, nq, split=False, tg=False); n = s.nn
        u = rng.normal(size=2 * n) * .02; d = rng.uniform(0, .6, n); s.u = u; s.d = d
        if cach == 'nmax':                 # dao ham tai phan tu duoc chon (argmax don tri voi u ngau nhien)
            p = s.psi(); m = np.zeros(n); np.maximum.at(m, s.el.ravel(), p.ravel()); s.lam = (p == m[s.el]).astype(float)
        s.cap_nhat_H()
        def Fd(d, e):                      # du hu hai: int g'(d) H e + Es'(d) e
            dq, eq = d[s.el] @ s.Nd.T, e[s.el] @ s.Nd.T
            return ((-2 * (1 - dq) * eq * s.Hq()) @ s.wd * s.area / 4).sum() + (s.Es(d + e) - s.Es(d - e)) / 2
        v = rng.normal(size=2 * n) * .02; e = rng.normal(size=n) * .1; h = 1e-5
        du = (E(s, u + h * v, d) - E(s, u - h * v, d)) / 2 / h; s.u = u; ru = v @ (s.Ku(d) @ u)
        dd = (E(s, u, d + h * e) - E(s, u, d - h * e)) / 2 / h; s.u = u; s.cap_nhat_H(); rd = Fd(d, e)
        # cheo: d/dd cua du chuyen vi theo e, va d/du cua du hu hai theo v; ca hai bac hai nen sai phan trung tam dung voi moi h
        h = .1 if cach != 'nmax' else 1e-5   # nmax: buoc nho de argmax khong doi
        c1 = v @ ((s.Ku(d + h * e) - s.Ku(d - h * e)) @ u) / 2 / h
        s.u = u + h * v; s.cap_nhat_H(); a = Fd(d, e); s.u = u - h * v; s.cap_nhat_H(); c2 = (a - Fd(d, e)) / 2 / h
        R.append([cach, nq, 'dao_ham_u', abs(du / ru - 1)]); R.append([cach, nq, 'dao_ham_d', abs(dd / rd - 1)]); R.append([cach, nq, 'bat_doi_xung', abs(c1 - c2) / max(abs(c1), abs(c2))])
for cach in ('nmean', 'l2', 'lump', 'nmax', 'dg0', 'quad'):
    for nq in ((0,) if cach in ('dg0', 'quad') else (0, 1, 2) if cach == 'l2' else (0, 1)):
        for split, tg in ((False, False), (True, True)):
            s = mo(cach, nq, split=split, tg=tg); top = s.xy[:, 1] > .5 - 1e-9; fix = np.zeros(2 * s.nn, bool); fix[1::2] = s.lk | top; fix[0::2] = top
            val = np.zeros(2 * s.nn); W = Au = Ad = D = Da = 0.; tang = 0.; Dm = np.inf; Lm = 0.; lc = None
            for t in np.linspace(0, .11, 23)[1:]:
                val[1::2][top] = t
                for j in range(40):
                    u0, d0 = s.u.copy(), s.d.copy(); s.giai_u(fix, val[fix]); K = s.A
                    if cach == 'nmax' and nq:      # doi lambda: so hang doi ngau L (ngoai can bang cua P tuyen tinh)
                        if lc is not None: l1 = s.lam; s.lam = lc; Lm += .5 * u0 @ (K @ u0) - .5 * u0 @ (s.Ku(s.d) @ u0); s.lam = l1
                        lc = s.lam.copy()
                    E0 = .5 * u0 @ (K @ u0)
                    w = (K @ s.u) @ (s.u - u0); du = s.u - u0; W += w; a = .5 * du @ (K @ du); Au += a
                    s.cap_nhat_H(); s.giai_d(); ad = s.gH(d0) + s.Es(d0) - s.gH(s.d) - s.Es(s.d); Ad += ad
                    e0 = s.Eel(d0) + s.Es(d0); e1 = s.Eel(s.d) + s.Es(s.d); dj = s.gH(d0) - s.gH(s.d) - s.Eel(d0) + s.Eel(s.d)
                    D += dj; Da += abs(dj); Dm = min(Dm, dj)
                    if j: tang = max(tang, e1 - (E0 + s.Es(d0)))
                    if abs(s.d - d0).max() < 1e-7: break
            Ec = s.Eel(s.d) + s.Es(s.d); R.append([cach, nq, f'split{int(split)}_max{int(tg)}', abs(Ec - (W - Au - Ad + D + Lm)) / W, D / W, Da / W, Dm / W, tang / W, s.d[s.lk].max(), Lm / W])
w = csv.writer(open('../ket_qua/kiem.csv', 'w')); w.writerow('cach,nq,phep_thu,du_tuong_doi,D_tren_W,tong_absD_tren_W,D_nho_nhat_moi_vong,tang_nang_luong_tai_co_dinh,d_max,L_doi_ngau_tren_W'.split(','))
for r in R: w.writerow([f'{x:.3e}' if isinstance(x, float) else x for x in r]); print(*[f'{x:.2e}' if isinstance(x, float) else x for x in r])
