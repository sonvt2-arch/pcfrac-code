"""pf2d (v14) + luu nhat quan lien hop: ung suat dung P*g(d) thay cho g(d). Ke thua de phan con lai trung v14 tung dong.
nq=0: cu; nq=1: nhat quan; nq=2: nhat quan, L2 tho (khong cat P*g am)."""
import os, sys, numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '../../../v14/code'))
from pf2d import PF, Q2, Q3, SG, truc, tim_toi_han

GOC = ('nmean', 'nmax')


class PFA(PF):
    def __init__(s, *a, nq=0, split=True, tg=True, **k):
        super().__init__(*a, **k); s.nq, s.split, s.tg = nq, split, tg
        if s.cach == 'lump': s.Np, s.gxp, s.gyp = s.N3, s.gx3, s.gy3
        mu, lam = s.mu, s.K - s.mu; C = np.array([[lam + 2 * mu, lam, 0], [lam, lam + 2 * mu, 0], [0, 0, mu]])
        hx = np.ptp(s.xy[s.el][:, :, 0], 1); hy = np.ptp(s.xy[s.el][:, :, 1], 1); h = hx.min()
        s.Z = (abs(hx - h) < 1e-6 * h) & (abs(hy - h) < 1e-6 * h)          # vung luoi deu: noi dung P*
        nq_ = s.gxp.shape[1]; B = np.zeros((s.ne, nq_, 3, 8))
        B[:, :, 0, 0::2] = B[:, :, 2, 1::2] = s.gxp; B[:, :, 1, 1::2] = B[:, :, 2, 0::2] = s.gyp
        s.Wq = (s.w3 if s.cach == 'lump' else np.full(nq_, 4 / nq_))[None] * s.area[:, None] / 4
        if nq and s.cach != 'lump': s.kp = np.einsum('eqai,ab,eqbj->eqij', B, C, B, optimize=True)
        s.Ai = np.bincount(s.el.ravel(), np.repeat(s.area / 4, 4), s.nn)   # int phi_i
        s.lam0 = (s.area[:, None] / 4) / s.Ai[s.el]; s.lam = s.lam0.copy(); s.gmin = 1.; s.khe_dn = 0.
        Zn = np.bincount(s.el.ravel(), np.repeat(~s.Z, 4), s.nn) == 0; s.Zq = Zn[s.el]

    def g3(s, d): return (1 - d[s.el] @ s.N3.T)**2 + s.kr
    def Gi(s, d): return np.bincount(s.el.ravel(), ((s.g3(d) * s.w3) @ s.N3 * s.area[:, None] / 4).ravel(), s.nn)   # int phi_i g

    def gsao(s, d):
        """P*g tai cac diem tinh psi."""
        G = s.Gi(d)
        if s.cach in GOC: return s.lam * G[s.el] / s.Wq
        c = G / s.Ai if s.cach == 'lump' else s.Ml.solve(s.M, G)
        g = c[s.el] @ s.Np.T if s.cach != 'lump' else c[s.el] @ s.N3.T
        s.gmin = min(s.gmin, g[s.Z].min())
        return np.maximum(g, 0) + s.kr if (s.cach == 'l2' and s.nq == 1) else g

    def Ku(s, d):
        ke = np.einsum('eq,eqij->eij', s.g3(d), s.ke)
        if s.nq:
            g = s.gsao(d)
            ke[s.Z] = np.einsum('eq,eqij->eij', g[s.Z], s.ke[s.Z]) if s.cach == 'lump' else np.einsum('eq,eqij->eij', (g * s.Wq)[s.Z], s.kp[s.Z])
        return s._lap(s.pu, ke)

    def giai_u(s, fix, val):
        if s.nq and s.cach == 'nmax' and s.u.any(): s.cap_lam()
        s.A = A = s.Ku(s.d); Af, b = s._khu(A, np.zeros(2 * s.nn), fix, val)
        if s.fac is not None:
            x, ok = s._cg(Af, b, s.u)
            if ok: s.u = x; return
        from pypardiso import PyPardisoSolver
        if s.fac is not None: s.fac.free_memory(everything=True)
        s.fac = PyPardisoSolver(); s.fac.factorize(Af.astype(float)); s.fA = Af; s.nfac += 1; s.u = s.fac.solve(Af, b)

    def cap_lam(s):
        """max_lam min_u (doi ngau cua nang luong cuc dai nut): cap nhat nhan, san 1e-6."""
        p = s.psi(); m = np.zeros(s.nn); np.maximum.at(m, s.el.ravel(), p.ravel()); e = 1e-12 * m.max()
        l = np.maximum(s.lam * (p + e) / (m[s.el] + e), 1e-6); l /= np.bincount(s.el.ravel(), l.ravel(), s.nn)[s.el]
        s.lam = np.where(s.Zq, l, s.lam0)

    def do_khe(s):
        """Khe doi ngau tuong doi trong Z: sum G_i (max - sum lam psi) / sum G_i max."""
        p = s.psi(); m = np.zeros(s.nn); np.maximum.at(m, s.el.ravel(), p.ravel()); G = s.Gi(s.d)
        t = np.bincount(s.el.ravel(), (s.lam * p).ravel(), s.nn); z = np.zeros(s.nn, bool); z[s.el[s.Zq]] = True
        return (G * (m - t))[z].sum() / (G * m)[z].sum()

    def psi(s):
        if s.split: return super().psi()
        ux = s.u[0::2][s.el]; uy = s.u[1::2][s.el]; f = lambda g, v: np.einsum('eqi,ei->eq', g, v)
        a, b, g = f(s.gxp, ux), f(s.gyp, uy), f(s.gyp, ux) + f(s.gxp, uy); t = a + b
        return .5 * s.K * t**2 + s.mu * ((a - t / 2)**2 + (b - t / 2)**2 + g**2 / 2)

    def cap_nhat_H(s):
        if not s.tg: s.H = np.full_like(s.H, -np.inf)
        if s.cach == 'lump':
            p = s.psi(); h = np.bincount(s.el.ravel(), ((p * s.w3) @ s.N3 * s.area[:, None] / 4).ravel(), s.nn) / s.Ai
            s.H = np.maximum(s.H, h)
        elif s.cach == 'nmean' and s.nq: s.H = np.maximum(s.H, np.bincount(s.el.ravel(), (s.lam0 * s.psi()).ravel(), s.nn))
        else: super().cap_nhat_H()

    def buoc(s, fix, val, tol=1e-5, maxit=400, dung=None):
        if not (s.nq and s.cach == 'nmax'): return super().buoc(fix, val, tol, maxit, dung)
        for k in range(maxit):                       # them dieu kien khe doi ngau < 1e-3
            g0 = (1 - s.d)**2; s.giai_u(fix, val); s.cap_nhat_H(); s.giai_d()
            if dung and dung(s): return -(k + 1)
            if abs((1 - s.d)**2 - g0).max() < tol:
                s.khe_dn = s.do_khe()
                if s.khe_dn < 1e-3: return k + 1
        return maxit

    # nang luong
    def Hq(s): return s.H[s.el] @ s.Nd.T if s.H.ndim == 1 and len(s.H) == s.nn else (s.H if s.H.ndim == 2 else np.repeat(s.H[:, None], len(s.wd), 1))
    def Eel(s, d): return .5 * s.u @ (s.Ku(d) @ s.u)
    def Es(s, d):
        e = d[s.el]; m = ((e @ s.Nd.T)**2 @ s.wd * s.area / 4).sum()
        return .5 * s.Gc * (m / s.ell + s.ell * np.einsum('ei,eij,ej->', e, s.lapl, e))
    def gH(s, d): return ((((1 - d[s.el] @ s.Nd.T)**2 + s.kr) * s.Hq()) @ s.wd * s.area / 4).sum()
