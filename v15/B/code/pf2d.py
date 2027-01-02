"""Ma phase-field AT2 doc lap (numpy/scipy + PARDISO), khong dung DOLFINx.

Nua tren cua mot tam doi xung qua mat khe y = 0 (mode I). Luoi tich tensor, phan tu Q1.
Khe hinh hoc: nut (x < x_tip, y = 0) tu do; day lien ket (x >= x_tip, y = 0) co u_y = 0.
Tach the tich - lech (K = lam + mu, 2D), dang lai: ung suat g(d) sigma0, luc day chi psi0+.
Cach luu H: dg0, quad, nmax, nmean, avg, l2. (Ghi de can nua duoi nen khong co o day.)
"""
import numpy as np, scipy.sparse as sp
from pypardiso import PyPardisoSolver

_g = np.array([-np.sqrt(.6), 0, np.sqrt(.6)]); _w = np.array([5, 8, 5]) / 9
Q3 = [(a, b, wa * wb) for a, wa in zip(_g, _w) for b, wb in zip(_g, _w)]
_r = 1 / np.sqrt(3); Q2 = [(a, b, 1.) for a in (-_r, _r) for b in (-_r, _r)]
SG = np.array([[-1, -1], [1, -1], [1, 1], [-1, 1]])




def gian(a, b, h0, r=1.15, hmax=np.inf):
    """Chia [a, b] tu co h0 o a, gian theo r (toi hmax); tra cac diem trong (a, b]."""
    L = abs(b - a); s = []; h = h0; t = 0
    while t < L * (1 - 1e-12):
        h = min(h * r, hmax); s.append(h); t += h
    s = np.array(s) * (L / t); return a + np.sign(b - a) * np.cumsum(s)


def truc(a, b, tip, h, Lt, Lp, r=1.15, hmax=np.inf):
    """Truc [a, b]: deu h tren [tip-Lt, tip+Lp] (cat o bien), nut trung tip."""
    nt = int(round(min(Lt, tip - a) / h)); np_ = int(round(min(Lp, b - tip) / h))
    m = tip + h * np.arange(-nt, np_ + 1)
    lo = gian(m[0], a, h, r, hmax)[::-1] if m[0] - a > 1e-9 * h else np.array([])
    hi = gian(m[-1], b, h, r, hmax) if b - m[-1] > 1e-9 * h else np.array([])
    return np.concatenate([lo, m, hi])


class PF:
    def __init__(s, X, Y, x_tip, E, nu, Gc, ell, cach, plane='strain', khe_hong=False, mask=None, kr=1e-7, w='AT2'):
        s.X, s.Y = X, Y; nx, ny = len(X) - 1, len(Y) - 1
        s.nn = (nx + 1) * (ny + 1); s.ne = nx * ny
        s.xy = np.array([(x, y) for y in Y for x in X])
        i, j = np.meshgrid(np.arange(nx), np.arange(ny)); a = (j * (nx + 1) + i).ravel()
        s.el = np.stack([a, a + 1, a + nx + 2, a + nx + 1], 1)
        hx = np.diff(X)[i.ravel()]; hy = np.diff(Y)[j.ravel()]; s.area = hx * hy
        mu = E / 2 / (1 + nu); lam = E * nu / (1 + nu) / (1 - 2 * nu)
        if plane == 'stress': lam = 2 * lam * mu / (lam + 2 * mu)
        s.K, s.mu, s.Gc, s.ell, s.cach, s.kr, s.w = lam + mu, mu, Gc, ell, cach, kr, w
        s.Ep = E / (1 - nu**2) if plane == 'strain' else E
        C = np.array([[lam + 2 * mu, lam, 0], [lam, lam + 2 * mu, 0], [0, 0, mu]])
        def sf(q):
            N = np.array([(1 + SG[:, 0] * a) * (1 + SG[:, 1] * b) / 4 for a, b, _ in q])
            dx = np.array([SG[:, 0] * (1 + SG[:, 1] * b) / 4 for a, b, _ in q])
            dy = np.array([SG[:, 1] * (1 + SG[:, 0] * a) / 4 for a, b, _ in q])
            return N, dx[None] * (2 / hx)[:, None, None], dy[None] * (2 / hy)[:, None, None], np.array([c for *_, c in q])
        s.N3, gx, gy, s.w3 = sf(Q3); s.gx3, s.gy3 = gx, gy
        Bm = np.zeros((s.ne, 9, 3, 8)); Bm[:, :, 0, 0::2] = gx; Bm[:, :, 1, 1::2] = gy; Bm[:, :, 2, 0::2] = gy; Bm[:, :, 2, 1::2] = gx
        s.ke = np.einsum('eqai,ab,eqbj,q,e->eqij', Bm, C, Bm, s.w3, s.area / 4, optimize=True)
        s.lapl = np.einsum('eqi,eqj,q,e->eij', gx, gx, s.w3, s.area / 4) + np.einsum('eqi,eqj,q,e->eij', gy, gy, s.w3, s.area / 4)
        # diem tinh psi: tam (dg0, avg), 4 nut (nmax, nmean), 2x2 (quad, l2)
        pts = {'dg0': [(0, 0, 1)], 'avg': [(0, 0, 1)], 'nmax': [(*c, 1) for c in SG], 'nmean': [(*c, 1) for c in SG]}.get(cach, Q2)
        s.Np, s.gxp, s.gyp, _ = sf(pts)
        s.qd = Q2 if cach == 'quad' else Q3
        s.Nd = sf(s.qd)[0]; s.wd = sf(s.qd)[3]
        s.NNd = np.einsum('qi,qj,q->qij', s.Nd, s.Nd, s.wd)
        s.dof = np.stack([2 * s.el, 2 * s.el + 1], 2).reshape(s.ne, 8)
        s.pu = s._mau(s.dof, 2 * s.nn); s.pd = s._mau(s.el, s.nn)
        s.mask = np.ones(s.ne, bool) if mask is None else mask(s.xy[s.el].mean(1))
        s.d = np.zeros(s.nn); s.H = np.zeros((s.ne, 4) if cach == 'quad' else (s.ne if cach == 'dg0' else s.nn))
        tol = 1e-9 * (X[-1] - X[0]); s.khe = (s.xy[:, 1] < Y[0] + tol) & (s.xy[:, 0] < x_tip + tol)
        s.ds = s.khe if khe_hong else np.zeros(s.nn, bool); s.d[s.ds] = 1.
        s.lk = (s.xy[:, 1] < Y[0] + tol) & (s.xy[:, 0] > x_tip - tol)
        s.cnt = np.bincount(s.el.ravel(), minlength=s.nn); s.An = np.bincount(s.el.ravel(), np.repeat(s.area, 4), s.nn)
        if cach == 'l2':
            m = np.einsum('qij,e->eij', s.NNd, s.area / 4); s.Ml = PyPardisoSolver(); s.M = s._lap(s.pd, m); s.Ml.factorize(s.M)
        s.u = np.zeros(2 * s.nn); s.x_tip = x_tip; s.fac = None; s.nfac = 0

    def _mau(s, dof, n):
        k = dof.shape[1]; r = np.repeat(dof, k, 1).ravel().astype(np.int64); c = np.tile(dof, (1, k)).ravel()
        u, inv = np.unique(r * n + c, return_inverse=True)
        ip = np.searchsorted(u // n, np.arange(n + 1)); return n, ip, (u % n).astype(np.int32), inv

    def _lap(s, p, ke):
        n, ip, ci, inv = p; return sp.csr_matrix((np.bincount(inv, ke.ravel(), len(ci)), ci, ip), shape=(n, n))

    @staticmethod
    def _khu(A, b, fix, val):
        """Khu bac tu do co dinh, giu mau."""
        f = np.zeros(A.shape[0]); f[fix] = val; b = b - A @ f; b[fix] = val
        D = sp.diags((~fix).astype(float)); A = (D @ A @ D + sp.diags(fix.astype(float) * abs(A.diagonal()).mean())).tocsr()
        b[fix] = val * abs(A.diagonal()[fix][0]) if fix.any() else val
        return A, b

    def giai_u(s, fix, val):
        g3 = (1 - s.d[s.el] @ s.N3.T)**2 + s.kr
        A = s._lap(s.pu, np.einsum('eq,eqij->eij', g3, s.ke)); s.A = A
        Af, b = s._khu(A, np.zeros(2 * s.nn), fix, val)
        # CG tien dieu kien bang phan ra cu; phan ra lai khi qua 25 vong
        if s.fac is not None:
            x, ok = s._cg(Af, b, s.u)
            if ok: s.u = x; return
        s.fac = PyPardisoSolver(); s.fac.factorize(Af.astype(float)); s.fA = Af; s.nfac += 1
        s.u = s.fac.solve(Af, b)

    def _cg(s, A, b, x0):
        P = lambda r: s.fac.solve(s.fA, r)
        x = x0.copy(); r = b - A @ x; nb = np.linalg.norm(b); z = P(r); p = z; rz = r @ z
        for k in range(25):
            if np.linalg.norm(r) < 1e-9 * nb: return x, True
            q = A @ p; a = rz / (p @ q); x = x + a * p; r = r - a * q; z = P(r); rz2 = r @ z; p = z + rz2 / rz * p; rz = rz2
        return x, False

    def psi(s):
        ux = s.u[0::2][s.el]; uy = s.u[1::2][s.el]
        e1 = np.einsum('eqi,ei->eq', s.gxp, ux); e2 = np.einsum('eqi,ei->eq', s.gyp, uy)
        g = np.einsum('eqi,ei->eq', s.gyp, ux) + np.einsum('eqi,ei->eq', s.gxp, uy); t = e1 + e2
        p = .5 * s.K * np.maximum(t, 0)**2 + s.mu * ((e1 - t / 2)**2 + (e2 - t / 2)**2 + g**2 / 2)
        return p * s.mask[:, None]

    def cap_nhat_H(s):
        p = s.psi(); c = s.cach
        if c == 'dg0': h = p[:, 0]
        elif c == 'quad': h = p
        elif c == 'nmax': h = np.zeros(s.nn); np.maximum.at(h, s.el.ravel(), p.ravel())
        elif c == 'nmean': h = np.bincount(s.el.ravel(), p.ravel(), s.nn) / s.cnt
        elif c == 'avg': h = np.bincount(s.el.ravel(), np.repeat(p[:, 0] * s.area, 4), s.nn) / s.An
        elif c == 'l2': h = s.Ml.solve(s.M, np.bincount(s.el.ravel(), (np.einsum('eq,qi,q->ei', p, s.Nd2, np.ones(4)) * s.area[:, None] / 4).ravel(), s.nn))
        s.H = np.maximum(s.H, h)

    def giai_d(s):
        if s.cach == 'dg0': Hq = np.repeat(s.H[:, None], len(s.wd), 1)
        elif s.cach == 'quad': Hq = s.H
        else: Hq = s.H[s.el] @ s.Nd.T
        # AT1: Gc 3/8 (d/ell + ell |grad d|^2); AT2: Gc/2 (d^2/ell + ell |grad d|^2)
        at1 = s.w == 'AT1'; m, src, cl = (0., 2 * Hq - 3 * s.Gc / (8 * s.ell), .75) if at1 else (s.Gc / s.ell, 2 * Hq, 1.)
        k = np.einsum('eq,qij,e->eij', 2 * Hq + m, s.NNd, s.area / 4) + cl * s.Gc * s.ell * s.lapl
        f = np.bincount(s.el.ravel(), (np.einsum('eq,qi,q->ei', src, s.Nd, s.wd) * s.area[:, None] / 4).ravel(), s.nn)
        A = s._lap(s.pd, k); fix = s.ds.copy(); lo = s.d; v = np.where(s.ds, 1., 0.)
        if at1: v = np.where(s.ds, 1., lo)
        if at1:
            # tap tich cuc doi ngau (PDAS): nut duoc tha ra khi nhan tu doi dau
            if not hasattr(s, 'fd'): s.fd = PyPardisoSolver()
            D = A.diagonal(); act = s.ds | ((A @ lo - f) > 0)
            for _ in range(200):
                Af, b = s._khu(A, f, act, v[act]) if act.any() else (A, f)
                d = s.fd.solve(Af, b)
                moi = s.ds | ((A @ d - f) - D * (d - lo) > 1e-12 * D)
                if (moi == act).all(): break
                act = moi
            else: s.pdas_loi = True
            s.d = np.clip(np.maximum(d, lo), 0, 1); return
        for _ in range(20):                       # rang buoc d >= d cu: tap tich cuc
            Af, b = s._khu(A, f, fix, v[fix]) if fix.any() else (A, f)
            if not hasattr(s, 'fd'): s.fd = PyPardisoSolver()
            d = s.fd.solve(Af, b); vp = (d < lo - 1e-10) & ~fix
            if not vp.any(): break
            fix |= vp; v[vp] = lo[vp]
        s.d = np.clip(np.maximum(d, lo), 0, 1)

    def buoc(s, fix, val, tol=1e-5, maxit=400, dung=None):
        """Mot buoc tai, lap so le. dung(s): dieu kien ngat som (vet da chay)."""
        for k in range(maxit):
            g0 = (1 - s.d)**2; s.giai_u(fix, val); s.cap_nhat_H(); s.giai_d()
            if abs((1 - s.d)**2 - g0).max() < tol: return k + 1
            if dung and dung(s): return -(k + 1)
        return maxit

    def mui(s, nguong=.95):
        """x lon nhat tren day lien ket co d > nguong."""
        q = s.lk & (s.d > nguong); return s.xy[q, 0].max() if q.any() else s.x_tip


_PF_init = PF.__init__
def _init(s, *a, **k):
    s.Nd2 = np.array([(1 + SG[:, 0] * p) * (1 + SG[:, 1] * q) / 4 for p, q, _ in Q2]); _PF_init(s, *a, **k)
PF.__init__ = _init


def tim_toi_han(s, datbien, dung, t0, dt, dtmin, tmax, tol=1e-5, maxit=1000, luc=None):
    """Tang tai t tu t0 theo buoc dt; khi vet chay (dung) thi khoi phuc va chia doi buoc toi dtmin.
    Tra (t cuoi con dung vung, luc lon nhat, so vong, co cham tran)."""
    t = 0.; ts = t0; Fm = -np.inf; vong = 0; tran = False
    while ts <= tmax:
        luu = (s.d.copy(), s.H.copy(), s.u.copy())
        k = s.buoc(*datbien(ts), tol=tol, maxit=maxit, dung=dung); vong += abs(k); tran |= k >= maxit
        if dung(s):
            s.d, s.H, s.u = luu
            if dt <= dtmin * 1.0001: return t, Fm, vong, tran
            dt /= 2; ts = t + dt; continue
        t = ts; Fm = max(Fm, luc(s)) if luc else Fm; ts = t + dt
    return np.nan, Fm, vong, tran
