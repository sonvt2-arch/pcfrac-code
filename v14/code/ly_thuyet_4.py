#!/usr/bin/env python3
"""Ly thuyet 4: kiem dang thuc nang luong roi rac cua so do so le voi truong lich su H.

Mot vong so le j -> j+1 (chung minh: doc/LY-THUYET-4-CAN-BANG-NANG-LUONG.md):
    d(E_el + E_s) = F1.dU - A_u - A_d + D
    D   = int (g(d_j) - g(d_j+1)) (H_j+1 - psi0(u_j+1))
    A_u = int g(d_j) psi0(u_j+1 - u_j) >= 0
    A_d = J_H(d_j) - J_H(d_j+1)        >= 0,   J_H(d) = int g(d) H + E_s(d)

Mo hinh nhu benchmark_A.py: Q1, lai (sigma = g sigma0, luc day psi0+ tach Amor), bien dang phang, AT2 / AT1,
bay cach luu, rang buoc d_j <= d <= 1 giai dung bang tap tich cuc.  Don vi: ell = Gc = E = 1.
Chi dung numpy, scipy.

  python3 ly_thuyet_4.py khep             dang thuc: 7 cach luu x AT2/AT1 x surfing/SENT, luoi tho
  python3 ly_thuyet_4.py bac              do lech khi cong don theo buoc tai thay vi tung vong
  python3 ly_thuyet_4.py surfing S N [M]  mot ca surfing, cach luu S, h = 1/N, mo hinh M (~1 phut o N = 2)
  python3 ly_thuyet_4.py AH               A_H buoc dau tren khe hinh hoc (muc S17)
  python3 ly_thuyet_4.py sent_cu KET_QUA  D - A tu loaddisp_*.txt da co (KET_QUA: thu muc ket-qua cua pcfrac-code)
  python3 ly_thuyet_4.py wu_cu KET_QUA    nhu tren, mo hinh dinh ket
"""
import sys
import time
import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import splu

NU, KR = 0.3, 1e-7
LAM, MU = NU / (1 + NU) / (1 - 2 * NU), 0.5 / (1 + NU)
K2 = LAM + MU
SCHEMES = ("dg0", "quad", "cg1", "cg1nmax", "cg1nmean", "cg1l2", "cg1avg")


def gauss(n):
    x, w = np.polynomial.legendre.leggauss(n)
    x, w = (x + 1) / 2, w / 2
    X, Y = np.meshgrid(x, x)
    return X.ravel(), Y.ravel(), np.outer(w, w).ravel()


def shape(xi, et):
    N = np.array([(1 - xi) * (1 - et), xi * (1 - et), (1 - xi) * et, xi * et]).T
    dx = np.array([-(1 - et), 1 - et, -et, et]).T
    dy = np.array([-(1 - xi), -xi, 1 - xi, xi]).T
    return N, dx, dy


class Mesh:
    """Luoi tich tenxo, khe hinh hoc y = 0, x < xt (nut doi tru dau khe)."""
    def __init__(s, xs, ys, xt):
        nx, ny = len(xs) - 1, len(ys) - 1
        s.nx, s.ny = nx, ny
        X, Y = np.meshgrid(xs, ys)
        s.x, s.y = X.ravel(), Y.ravel()
        j0 = int(np.argmin(abs(ys)))
        row = np.arange(nx + 1) + j0 * (nx + 1)
        dup = row[xs < xt - 1e-9]
        new = np.arange(len(dup)) + len(s.x)
        I, J = np.meshgrid(np.arange(nx), np.arange(ny))
        a = (I + J * (nx + 1)).ravel()
        c = np.array([a, a + 1, a + nx + 1, a + nx + 2]).T
        mp = np.arange(len(s.x))
        mp[dup] = new
        up = J.ravel() >= j0
        c[up] = mp[c[up]]                       # mat tren dung ban sao
        s.x, s.y = np.r_[s.x, s.x[dup]], np.r_[s.y, s.y[dup]]
        s.up = np.r_[np.zeros(len(X.ravel()), bool), np.ones(len(dup), bool)]
        s.c, s.nn, s.ne = c, len(s.x), len(c)
        s.hx, s.hy = np.diff(xs)[I.ravel()], np.diff(ys)[J.ravel()]
        s.cx, s.cy = xs[:-1][I.ravel()] + s.hx / 2, ys[:-1][J.ravel()] + s.hy / 2
        s.area = s.hx * s.hy
        s.x0, s.x1, s.y0, s.y1 = xs[0], xs[-1], ys[0], ys[-1]


class Pat:
    """khuon thua co dinh: cong phan tu -> CSR bang bincount"""
    def __init__(s, i, j, n):
        k, s.inv = np.unique(i * n + j, return_inverse=True)
        s.nz, s.n = len(k), n
        s.ind = (k % n).astype(np.int32)
        s.ptr = np.searchsorted(k // n, np.arange(n + 1)).astype(np.int32)

    def __call__(s, A):
        return sp.csr_matrix((np.bincount(s.inv, A.ravel(), s.nz), s.ind, s.ptr), (s.n, s.n))


class Prob:
    def __init__(s, m, scheme, model="AT2", split="amor"):
        s.m, s.scheme, s.model, s.split = m, scheme, model, split
        s.cw = 2.0 if model == "AT2" else 8 / 3
        s.q3 = s.quad(3)
        s.q2 = s.quad(2)
        s.vert = s.quad(None)
        s.cen = s.quad(1)
        c = m.c
        s.ed = np.stack([2 * c, 2 * c + 1], 2).reshape(m.ne, 8)
        s.iu = np.repeat(s.ed, 8, 1).ravel()
        s.ju = np.tile(s.ed, (1, 8)).ravel()
        s.id = np.repeat(c, 4, 1).ravel()
        s.jd = np.tile(c, (1, 4)).ravel()
        N, gx, gy, w = s.q2                        # du bac cho M, K va H N N
        M = np.einsum('eq,qa,qb->eab', w, N, N)
        K = np.einsum('eq,eqa,eqb->eab', w, gx, gx) + np.einsum('eq,eqa,eqb->eab', w, gy, gy)
        s.Me = M
        csr = lambda A: sp.csr_matrix((A.ravel(), (s.id, s.jd)), (m.nn, m.nn))
        s.M = csr(M)
        s.S = (2 / s.cw) * (csr(K) + (s.M if model == "AT2" else 0 * s.M))
        s.l = (np.asarray(s.M.sum(1)).ravel() / s.cw) if model == "AT1" else np.zeros(m.nn)
        s.Mlu = splu(s.M.tocsc()) if scheme == "cg1l2" else None
        s.cnt = np.bincount(c.ravel(), minlength=m.nn)
        s.den = np.bincount(c.ravel(), np.repeat(m.area, 4), m.nn)
        s.d = np.zeros(m.nn)
        s.u = np.zeros(2 * m.nn)
        nH = {"dg0": m.ne, "quad": (m.ne, 4)}.get(scheme, m.nn)
        s.H = np.zeros(nH)
        s.Hq = np.zeros((m.ne, 9))                  # max psi+ that tai diem 3x3
        s.tot = dict.fromkeys(("Au", "Ad", "D", "Dluu", "Dtach", "Dmap", "Dnho"), 0.0)
        s.De = np.zeros(m.ne)

    def quad(s, n):
        if n is None:
            xi, et, w = np.array([0, 1, 0, 1.]), np.array([0, 0, 1, 1.]), np.full(4, .25)
        else:
            xi, et, w = gauss(n)
        N, dx, dy = shape(xi, et)
        m = s.m
        return N, dx[None] / m.hx[:, None, None], dy[None] / m.hy[:, None, None], w[None] * m.area[:, None]

    def strain(s, u, q):
        _, gx, gy, _ = q
        U = u.reshape(-1, 2)[s.m.c]
        return (np.einsum('eqa,ea->eq', gx, U[..., 0]), np.einsum('eqa,ea->eq', gy, U[..., 1]),
                np.einsum('eqa,ea->eq', gy, U[..., 0]) + np.einsum('eqa,ea->eq', gx, U[..., 1]))

    def psi(s, u, q):
        """(psi0, psi0+)"""
        a, b, g = s.strain(u, q)
        t = a + b
        dev = MU * ((a - b) ** 2 / 2 + g ** 2 / 2)
        full = K2 / 2 * t ** 2 + dev
        return full, (K2 / 2 * np.maximum(t, 0) ** 2 + dev if s.split == "amor" else full)

    def g(s, d, q):
        return (1 - d[s.m.c] @ q[0].T) ** 2 + KR

    def Kmat(s, d):
        if not hasattr(s, "Kq"):
            N, gx, gy, w = s.q3
            B = np.zeros((s.m.ne, 9, 3, 8))
            B[:, :, 0, 0::2] = gx
            B[:, :, 1, 1::2] = gy
            B[:, :, 2, 0::2] = gy
            B[:, :, 2, 1::2] = gx
            C = np.array([[LAM + 2 * MU, LAM, 0], [LAM, LAM + 2 * MU, 0], [0, 0, MU]])
            s.Kq = np.einsum('eqia,ij,eqjb,eq->eqab', B, C, B, w, optimize=True).reshape(s.m.ne, 9, 64)
            s.pu = Pat(s.iu, s.ju, 2 * s.m.nn)
            s.pd = Pat(s.id, s.jd, s.m.nn)
        A = np.matmul(s.g(d, s.q3)[:, None, :], s.Kq)[:, 0]
        return s.pu(A)

    def store(s, u):
        m, k = s.m, s.scheme
        nod = lambda v: np.bincount(m.c.ravel(), v.ravel(), m.nn)
        if k == "dg0":
            return s.psi(u, s.cen)[1][:, 0]
        if k == "quad":
            return s.psi(u, s.q2)[1]
        if k == "cg1avg":
            return nod(np.repeat(s.psi(u, s.cen)[1] * m.area[:, None], 4, 1)) / s.den
        if k == "cg1l2":
            return s.Mlu.solve(nod(np.einsum('eq,qa->ea', s.q2[3] * s.psi(u, s.q2)[1], s.q2[0])))
        v = s.psi(u, s.vert)[1]
        if k == "cg1nmean":
            return nod(v) / s.cnt
        out = np.zeros(m.nn)
        if k == "cg1nmax":
            np.maximum.at(out, m.c.ravel(), v.ravel())
        else:                                      # cg1: phan tu ghi sau cung thang
            out[m.c.ravel()] = v.ravel()
        return out

    def HM(s):
        """ma tran int H Na Nb, vec to int H Na (cau phuong du bac; quad: 2x2 nhu ma)"""
        N, _, _, w = s.q2
        Hq = s.Hat(s.q2)
        A = np.einsum('eq,qa,qb->eab', w * Hq, N, N)
        return (s.pd(A),
                np.bincount(s.m.c.ravel(), A.sum(2).ravel(), s.m.nn))

    def Hat(s, q):
        if s.scheme == "dg0":
            return np.repeat(s.H[:, None], q[0].shape[0], 1)
        if s.scheme == "quad":
            return s.H
        return s.H[s.m.c] @ q[0].T

    def Es(s, d):
        return 0.5 * d @ (s.S @ d) + s.l @ d

    def solve_d(s, A, b, lo):
        """min 1/2 d A d - b d, lo <= d <= 1: tap tich cuc nguyen thuy-doi ngau."""
        d = lo.copy()
        aL, aU = lo >= 1 - 1e-14, np.zeros(len(lo), bool)
        aL = aL | getattr(s, "aL0", A @ d - b > 0)       # khoi dau bang tap cua vong truoc
        A = A.tocsr()
        for it in range(60):
            fr = np.flatnonzero(~(aL | aU))
            d = np.where(aU, 1.0, lo)
            if len(fr):
                Af = A[fr]
                r = b[fr] - Af @ np.where(aL | aU, d, 0)
                d[fr] = splu(Af[:, fr].tocsc(), permc_spec="MMD_AT_PLUS_A", diag_pivot_thresh=0.,
                             options=dict(SymmetricMode=True)).solve(r)
            R = A @ d - b
            nL = np.where(aL, R > 0, d < lo) | (lo >= 1 - 1e-14)
            nU = np.where(aU, R < 0, d > 1) & ~nL
            if (nL == aL).all() and (nU == aU).all():
                break
            aL, aU = nL, nU
        else:
            s.pdas_fail = getattr(s, "pdas_fail", 0) + 1
        s.aL0 = aL
        return np.minimum(np.maximum(d, lo), 1)

    def solve_u(s, A, b, x):
        """CG tien dieu kien bang LU cua vong truoc (phan du 1e-13); qua 12 vong thi phan ra lai."""
        lu, nb = getattr(s, "lu", None), np.linalg.norm(b)
        if lu is not None and lu.shape == A.shape:
            r = b - A @ x
            z = lu.solve(r)
            p, rz = z, r @ z
            for _ in range(12):
                if np.linalg.norm(r) <= 1e-13 * nb:
                    return x
                q = A @ p
                al = rz / (p @ q)
                x, r = x + al * p, r - al * q
                z = lu.solve(r)
                rz, r0 = r @ z, rz
                p = z + rz / r0 * p
        s.lu = splu(A.tocsc(), permc_spec="MMD_AT_PLUS_A", diag_pivot_thresh=0., options=dict(SymmetricMode=True))
        return s.lu.solve(b)

    def step(s, fix, ub, tol=1e-6, maxit=200):
        """mot buoc tai; tra ve cong ngoai F1.dU va so vong so le"""
        free = np.setdiff1d(np.arange(2 * s.m.nn), fix)
        W = Wt = 0.0
        d0 = s.d.copy()
        r_n = s.Kmat(s.d) @ s.u if ub is not None else None
        for k in range(maxit):
            K = s.Kmat(s.d)
            un = s.u.copy()
            un[fix] = ub
            Kf = K[free]
            un[free] = s.solve_u(Kf[:, free], -(Kf[:, fix] @ ub), s.u[free])
            du = un - s.u
            f = K @ un
            W += f[fix] @ du[fix]
            if k == 0:
                Wt = 0.5 * (f[fix] + r_n[fix]) @ du[fix]   # cong hinh thang: truoc / sau khi tang tai
            s.tot["Au"] += 0.5 * du @ (K @ du)
            s.u = un
            p0, pp = s.psi(un, s.q3)
            s.H = np.maximum(s.H, s.store(un))
            s.Hq = np.maximum(s.Hq, pp)
            HM, Hb = s.HM()
            d1 = s.solve_d(s.S + 2 * HM, 2 * Hb - s.l, s.d)
            # nang luong bai hu hong, tinh thang J_H = int g H + E_s
            w2, w3 = s.q2[3], s.q3[3]
            Hq2 = s.Hat(s.q2)
            dg2 = s.g(s.d, s.q2) - s.g(d1, s.q2)
            dg3 = s.g(s.d, s.q3) - s.g(d1, s.q3)
            gH = np.sum(w2 * dg2 * Hq2, 1)                 # int (-dg) H, dung cau phuong cua bai hu hong
            if s.scheme != "quad":                         # (1-d)^2 H: bac 3 moi phuong, 2x2 dung
                gH = np.sum(w3 * dg3 * s.Hat(s.q3), 1)
            De = gH - np.sum(w3 * dg3 * p0, 1)
            s.De += De
            s.tot["D"] += De.sum()
            s.tot["Dtach"] -= np.sum(w3 * dg3 * (p0 - pp))
            s.tot["Dluu"] += gH.sum() - np.sum(w3 * dg3 * pp)
            nho = np.sum(w3 * dg3 * (s.Hq - pp))
            s.tot["Dnho"] += nho
            s.tot["Dmap"] += gH.sum() - np.sum(w3 * dg3 * s.Hq)
            s.tot["Ad"] += gH.sum() - (s.Es(d1) - s.Es(s.d))
            s.minAd = min(getattr(s, "minAd", 0), gH.sum() - (s.Es(d1) - s.Es(s.d)))
            s.minDluu = min(getattr(s, "minDluu", 0), gH.sum() - np.sum(w3 * dg3 * pp))
            conv = np.max(abs((1 - d1) ** 2 - (1 - s.d) ** 2))
            s.d = d1
            if conv < tol:
                break
        # dang cong don theo buoc tai (dau mut cuoi buoc)
        p0, _ = s.psi(s.u, s.q3)
        dg = lambda q: s.g(d0, q) - s.g(s.d, q)
        dd = s.d - d0
        mid = lambda q: 2 * (1 - s.d[s.m.c] @ q[0].T) * (dd[s.m.c] @ q[0].T)
        qH = s.q2 if s.scheme == "quad" else s.q3
        D_buoc = np.sum(qH[3] * dg(qH) * s.Hat(qH)) - np.sum(s.q3[3] * dg(s.q3) * p0)
        D_mut = np.sum(qH[3] * mid(qH) * s.Hat(qH)) - np.sum(s.q3[3] * mid(s.q3) * p0)
        return W, Wt, k + 1, D_buoc, D_mut

    def Eel(s):
        return np.sum(s.q3[3] * s.g(s.d, s.q3) * s.psi(s.u, s.q3)[0])

    def Jint(s, xt, r1, r2):
        m = s.m
        N, gx, gy, w = s.q3
        qn = np.clip((r2 - np.hypot(m.x - xt, m.y)) / (r2 - r1), 0, 1)[m.c]
        q1, q2 = np.einsum('eqa,ea->eq', gx, qn), np.einsum('eqa,ea->eq', gy, qn)
        a, b, g = s.strain(s.u, s.q3)
        U = s.u.reshape(-1, 2)[m.c]
        ux, vx = np.einsum('eqa,ea->eq', gx, U[..., 0]), np.einsum('eqa,ea->eq', gx, U[..., 1])
        sx, sy, t = (LAM + 2 * MU) * a + LAM * b, (LAM + 2 * MU) * b + LAM * a, MU * g
        p = s.psi(s.u, s.q3)[0]
        return np.sum(w * s.g(s.d, s.q3) * ((sx * ux + t * vx) * q1 + (t * ux + sy * vx) * q2 - p * q1))

    def xtip(s):
        k = (abs(s.m.y) < 1e-9) & (s.d > 0.5) & ~s.m.up
        return s.m.x[k].max() if k.any() else 0.0


def ukfield(x, y, up, xc, K):
    dx = x - xc
    r = np.hypot(dx, y)
    th = np.arctan2(y, dx)
    th = np.where((abs(y) < 1e-12) & (dx < 0), np.where(up, np.pi, -np.pi), th)
    kap = 3 - 4 * NU
    c = K / (2 * MU) * np.sqrt(r / (2 * np.pi)) * (kap - np.cos(th))
    return c * np.cos(th / 2), c * np.sin(th / 2)


def graded(a, b, lo, hi, h, q=1.25, hmax=1.0):
    """deu h tren [lo, hi], tho dan ra [a, b]"""
    mid = np.linspace(lo, hi, int(round((hi - lo) / h)) + 1)

    def ra(L):
        p, st = [0.0], h
        while p[-1] < L - 1e-12:
            st = min(st * q, hmax)
            p.append(p[-1] + st)
        return np.array(p) * L / p[-1] if L > 0 else np.array([0.0])
    return np.r_[lo - ra(lo - a)[:0:-1], mid, hi + ra(b - hi)[1:]]


def surf_mesh(N, da_max):
    h = 1 / N
    return Mesh(graded(-15, da_max + 15, -1, da_max + 2, h, 1.3, 1.25), graded(-15, 15, -1.5, 1.5, h, 1.3, 1.25), 0.0), h


def run_surf(scheme, N, model="AT2", nadv=24, nr=10, da=0.25, maxit=200, fine=1, log=True, tol=1e-6):
    m, h = surf_mesh(N, nadv * da)
    P = Prob(m, scheme, model)
    Gfac = 1 + h / (P.cw)
    Kap = np.sqrt(Gfac / (1 - NU ** 2))
    bn = np.flatnonzero(np.isclose(m.x, m.x0) | np.isclose(m.x, m.x1) | np.isclose(m.y, m.y0) | np.isclose(m.y, m.y1))
    fix = np.stack([2 * bn, 2 * bn + 1], 1).ravel()
    out, W, Wt, Ds, Dm = [], 0, 0, 0, 0
    t0 = time.time()
    for n in range(1, (nr + nadv) * fine + 1):
        s = n / fine
        ux, uy = ukfield(m.x[bn], m.y[bn], m.up[bn], da * max(0, s - nr), Kap * min(1, s / nr))
        a, b, k, db, de = P.step(fix, np.stack([ux, uy], 1).ravel(), maxit=maxit, tol=tol)
        W += a
        Wt += b
        Ds += db
        Dm += de
        E, S = P.Eel(), P.Es(P.d)
        T = P.tot
        res = (E + S) - (W - T["Au"] - T["Ad"] + T["D"])
        xt = P.xtip()
        J = P.Jint(xt, 5.0, 10.0)
        out.append((s, xt, J, S, T["D"], T["Dluu"], T["Dtach"], T["Dmap"], T["Dnho"], T["Au"], T["Ad"], W, E, res, k, Wt, Ds, Dm))
    o = np.array(out)
    if log:
        print(f"# {scheme} N={N} {model}: {m.ne} phan tu, {time.time()-t0:.0f} s, vong max {o[:,14].max():.0f}, "
              f"|phan du|/W max {np.max(abs(o[:,13])/o[:,11].max()):.1e}, min A_d {P.minAd:.1e}, min D_luu {P.minDluu:.1e}, "
              f"PDAS hong {getattr(P,'pdas_fail',0)}", flush=True)
    return P, o, Gfac


def dong(scheme, N, model="AT2", nadv=48, **kw):
    """Lan dung, cua so x_c = 4..12 ell: moi tong cong don chia cho do tien cua dinh nut x_t.
    G_tong = d(W - E_el)/da = E_s' - D' + A' la dang thuc.  J (vanh r = 5..10 ell, nhu 12-G) nho hon G_tong mot it
    vi hu hong khuech tan nam ngoai vanh."""
    P, o, G = run_surf(scheme, N, model, nadv=nadv, **kw)
    n0 = int(np.argmin(abs(o[:, 0] - (10 + 16))))
    df = lambda c: o[-1, c] - o[n0, c]
    J = o[n0 + 1:, 2].mean()
    ast = df(1)                      # do tien cua dinh nut trong cua so (= 8 ell khi dung)
    Gt = (df(11) - df(12)) / ast
    r = lambda c: df(c) / ast
    A = r(9) + r(10)
    print(f"{scheme:9s} 1/{N:<3d} {model} J {J:.4f} (dao dong {o[n0+1:,2].std():.4f}) J/Geff {J/G:.4f} | G_tong {Gt:.4f} | xt tien {df(1):.3f}/8 | "
          f"Es' {r(3):.4f} m {(r(3)-1)*P.cw*N:.2f} | D' {r(4):+.4f} (map {r(7):+.4f} nho {r(8):+.4f} tach {r(6):+.4f}) | "
          f"A' {A:.4f} (Au {r(9):.4f} Ad {r(10):.4f}) | D'-A' {r(4)-A:+.4f}", flush=True)
    y = np.round(abs(P.m.cy) * N + 0.5).astype(int)
    print("          D theo hang phan tu tinh tu mat nut (1 = ke mat nut), phan cua tong D: "
          + " ".join(f"{k}:{P.De[y == k].sum()/P.De.sum():+.3f}" for k in range(1, 7)), flush=True)
    return P, o


def sent(scheme, N, model="AT2", nst=20, maxit=60, W_=10.0, umax=None):
    """tam vuong nho canh 2W_, khe toi giua, keo deu canh tren (bien nhu SENT, grip slip)"""
    h = 1 / N
    m = Mesh(graded(-W_, W_, -1, 4, h), graded(-W_, W_, -1.5, 1.5, h), 0.0)
    P = Prob(m, scheme, model)
    bot, top = np.flatnonzero(np.isclose(m.y, m.y0)), np.flatnonzero(np.isclose(m.y, m.y1))
    cor = bot[np.argmin(m.x[bot])]
    fix = np.r_[2 * bot + 1, 2 * top + 1, 2 * cor]
    W, out = 0, []
    for n in range(1, nst + 1):
        ub = np.r_[np.zeros(len(bot)), np.full(len(top), umax * n / nst), 0]
        a, b, k, db, de = P.step(fix, ub, maxit=maxit)
        W += a
        T = P.tot
        E, S = P.Eel(), P.Es(P.d)
        F = 2 * E / (umax * n / nst)
        out.append((umax * n / nst, F, S, T["D"], T["Au"] + T["Ad"], W, E, E + S - (W - T["Au"] - T["Ad"] + T["D"]), k))
    return P, np.array(out)


def cmd_khep():
    print("## Surfing, h = 1/2, 34 buoc: do lon phan du / cong ngoai, dau tung vong")
    for mod in ("AT2", "AT1"):
        for s in SCHEMES:
            run_surf(s, 2, mod, nadv=24)
    print("## SENT nho (canh 20 ell), h = 1/2, 20 buoc, toi da 60 vong (chua hoi tu o buoc vo: van phai khep)")
    for mod in ("AT2", "AT1"):
        for s in SCHEMES:
            P, o = sent(s, 2, mod, umax=8.0)
            i = o[:, 1].argmax()
            print(f"{mod} {s:9s} Fmax {o[i,1]:.4f} (buoc {i+1}) | tai dinh D/W {o[i,3]/o[i,5]:+.5f} A/W {o[i,4]/o[i,5]:.5f} | cuoi D/W "
                  f"{o[-1,3]/o[-1,5]:+.3f} A/W {o[-1,4]/o[-1,5]:.3f} | phan du/W {np.max(abs(o[:,7]))/o[-1,5]:.1e} | "
                  f"min A_d {P.minAd:.1e} min D_luu {P.minDluu:.1e} | vong max {o[:,8].max():.0f} | PDAS hong {getattr(P,'pdas_fail',0)}", flush=True)


def cmd_bac():
    print("## Cong don theo buoc tai, surfing h = 1/2, cuc dai nut: sai lech so voi D chinh xac tung vong, va E+Es-(Wt+D_buoc)")
    for s in ("cg1nmax", "quad", "dg0"):
        for f in (1, 2, 4, 8):
            P, o, _ = run_surf(s, 2, nadv=16, fine=f, log=False)
            T, l = P.tot, o[-1]
            W = l[11]
            print(f"{s:8s} buoc ell/{4*f:<2d} D/W {T['D']/W:+.5f} | D_buoc-D {(l[16]-T['D'])/W:+.2e} | D_mut-D {(l[17]-T['D'])/W:+.2e} | "
                  f"A/W {(T['Au']+T['Ad'])/W:.2e} | W_thang-W {(l[15]-W)/W:+.2e} | phan du W_thang+D_buoc {((l[12]+l[3])-(l[15]+l[16]))/W:+.2e}", flush=True)


def cmd_AH():
    """SENT 1 mm, khe hinh hoc, nghiem dan hoi (d = 0), don vi ell = 0.01 mm: canh 100, hop R = [0,4]x[-4,4]"""
    for N in (1, 2, 4):
        for ten in ("khe", "hang nut d=1"):
            h = 1 / N
            nn = 100 * N
            if N < 4:
                xs = np.linspace(-50, 50, nn + 1)
            else:
                xs = graded(-50, 50, -6, 6, h)
            m = Mesh(xs, xs.copy(), 0.0 if ten == "khe" else -1e9)
            P = Prob(m, "cg1")
            if ten != "khe":                      # d cua hang nut d = 1, H = 0
                fx = (abs(m.y) < 1e-9) & (m.x < 1e-9)
                fr = np.flatnonzero(~fx)
                d = fx.astype(float)
                d[fr] = splu(P.S[fr][:, fr].tocsc()).solve(-(P.S[fr] @ d))
                P.d = d
            bot, top = np.flatnonzero(np.isclose(m.y, m.y0)), np.flatnonzero(np.isclose(m.y, m.y1))
            fix = np.r_[2 * bot + 1, 2 * top + 1, 2 * bot, 2 * top]     # --grip clamp
            ub = np.r_[np.zeros(len(bot)), np.ones(len(top)), np.zeros(len(bot) + len(top))]
            free = np.setdiff1d(np.arange(2 * m.nn), fix)
            K = P.Kmat(P.d)
            u = np.zeros(2 * m.nn)
            u[fix] = ub
            u[free] = splu(K[free][:, free].tocsc(), permc_spec="MMD_AT_PLUS_A").solve(-(K[free][:, fix] @ ub))
            box = (m.cx > 0) & (m.cx < 4) & (abs(m.cy) < 4)
            T, B = box & (m.cy > 0), box & (m.cy < 0)
            pU = np.sum(P.q3[3] * P.psi(u, P.q3)[1], 1)
            H = P.store(u)
            Ie = m.area[:, None] * H[m.c] / 4          # phan gop tung nut
            tot = Ie[box].sum()
            sg = np.where(m.cy > 0, 1, -1)[:, None] * box[:, None]
            yn = m.y[m.c]
            xn = m.x[m.c]
            hang0 = (Ie * sg * (abs(yn) < 1e-9)).sum() / tot
            ngoai = (Ie * sg * (abs(yn) > 1e-9)).sum() / tot
            sau = (Ie * sg * (abs(yn) > 1e-9) * (np.hypot(xn, yn) < 2 * h * 1.001)).sum() / tot
            print(f"{ten:13s} h/ell = 1/{N}: A_H {(Ie*sg).sum()/tot:+.4e}  A_psi {(pU*sg[:,0]).sum()/pU[box].sum():+.1e} | "
                  f"nut tren hang y=0 {hang0:+.1e}, nut ngoai hang {ngoai:+.4e} (trong 2h quanh dinh {sau:+.4e}) | "
                  f"A_H/(h/ell) {(Ie*sg).sum()/tot*N:+.4f}", flush=True)
            # theo |y| cua nut
            ys = [0.5, 1, 1.5, 2, 3, 4.01]
            lo = 0
            s_ = []
            for y in ys:
                k = (abs(yn) > lo + 1e-9) & (abs(yn) <= y + 1e-9)
                s_.append(f"({lo:g},{y:g}] {(Ie*sg*k).sum()/tot:+.4f}")
                lo = y
            print("      theo |y| cua nut: " + "  ".join(s_), flush=True)
            if ten == "khe":                      # ban do nguoi ghi cua DOLFINx: 9 nut cot x = 0, 0 <= y <= 4 do o tren-trai ghi sau
                v = P.psi(u, P.vert)[1]
                H2 = H.copy()
                for n in np.flatnonzero((abs(m.x) < 1e-9) & (m.y > -1e-9) & (m.y < 4 + 1e-9)):
                    H2[n] = v[np.flatnonzero(m.c[:, 1] == n)[0], 1]
                I2 = m.area * H2[m.c].mean(1)
                print(f"      cot x = 0, y >= 0 do o tren-trai ghi sau: A_H {(I2[T].sum()-I2[B].sum())/I2[box].sum():+.6e}"
                      + ("  (do tren benchmark_A: +3.887760e-03)" if N == 2 else ""), flush=True)


def tim_loaddisp(R):
    import glob
    import os
    ten = {}
    for p in sorted(glob.glob(R + "/**/loaddisp_*.txt", recursive=True)):
        ten.setdefault(os.path.basename(p)[9:-4], p)
    return ten


def can_bang(p, Gc):
    """u, F, Gc*Gamma, cong hinh thang W, va D - A = F u/2 + Gc Gamma - W (dung khi sigma = g sigma0 va tai ti le)"""
    u, F, _, G, _ = np.loadtxt(p).T
    u, F, G = np.r_[0, u], np.r_[0, abs(F)], Gc * np.r_[0, G]
    W = np.r_[0, np.cumsum(.5 * (F[1:] + F[:-1]) * np.diff(u))]
    return u, F, G, W, .5 * F * u + G - W


def cmd_wu_cu(R):
    """mo hinh dinh ket (Wu), cac lan chay LE_WUc: Gc = 2.55e-4"""
    ten = tim_loaddisp(R)
    for n in sorted(k for k in ten if "LE_WUc" in k):
        u, F, G, W, r = can_bang(ten[n], 2.55e-4)
        i = F.argmax()
        v = 8.5e-5
        print(f"{n:32s} Fmax {F[i]:.4f} o u {u[i]:.2e} | D - A tai dinh {r[i]:+.3e} ({100*r[i]/W[i]:+.2f} % cong ngoai) | "
              f"o u = {v:g}: F {np.interp(v, u, F):.4f}  Gc.Gamma {np.interp(v, u, G):.3e}  D - A {np.interp(v, u, r):+.2e}")


def cmd_sent_cu(R):
    ten = tim_loaddisp(R)
    B = [("AT2 khe 1/2", 2.7, [("dg0", "KB_dg0_geo_n1"), ("quad", "KD_quad_geo_n1"), ("cg1", "KB_cg1_geo_n1"), ("cg1nmax", "KB_cg1nmax_geo_n1"),
          ("cg1nmean", "KB_cg1nmean_geo_n1"), ("cg1l2", "KB_cg1l2_geo_n1"), ("cg1avg", "KB_cg1avg_geo_n1")]),
         ("AT2 khe 1/4", 2.7, [("dg0", "KB_dg0_geo_nx400_n1"), ("quad", "KD_quad_geo_nx400_n1"), ("cg1", "KB_cg1_geo_nx400_n1"),
          ("cg1nmax", "KB_cg1nmax_geo_nx400_n1"), ("cg1nmean", "KB_cg1nmean_geo_nx400_n1"), ("cg1l2", "KB_cg1l2_geo_nx400_n1"),
          ("cg1avg", "KB_cg1avg_geo_nx400_n1")]),
         ("AT2 khe 1/8", 2.7, [("dg0", "L12A_dg0_k1"), ("quad", "KD_quad_geo_nx800_n4"), ("cg1", "KE_cg1_geo_nx800_n4"), ("cg1nmax", "L12A_cg1nmax_k1"),
          ("cg1nmean", "L12A_cg1nmean_k1"), ("cg1l2", "KD_cg1l2_geo_nx800_n4"), ("cg1avg", "KD_cg1avg_geo_nx800_n4")])]
    for t, Gc, L in B:
        print("## " + t)
        rows = []
        for s, n in L:
            u, F, G, W, r = can_bang(ten[n], Gc)
            i = F.argmax()
            rows.append((s, F[i], r[i], r[i] / W[i]))
        q = dict((r[0], r[1]) for r in rows)["quad"]
        for s, F, r, rw in rows:
            print(f"{s:9s} Fmax {F:8.2f} ({100*(F/q-1):+6.2f} % so quad)  D - A tai dinh {r:+.3e} N ({100*rw:+.4f} % cong ngoai)")
        rk = lambda v: np.argsort(np.argsort(v))
        a, b = rk([-r[1] for r in rows]), rk([r[2] for r in rows])
        n = len(rows)
        print(f"Spearman(-Fmax, D - A) = {1-6*np.sum((a-b)**2)/(n*(n*n-1)):.3f}  (n = {n})")


if __name__ == "__main__":
    a = sys.argv[1:] or ["khep"]
    if a[0] == "khep":
        cmd_khep()
    elif a[0] == "bac":
        cmd_bac()
    elif a[0] == "surfing":
        dong(a[1], int(a[2]), a[3] if len(a) > 3 else "AT2")
    elif a[0] == "AH":
        cmd_AH()
    elif a[0] in ("sent_cu", "wu_cu"):
        if len(a) < 2:
            sys.exit("can duong dan thu muc ket-qua cua kho pcfrac-code")
        (cmd_sent_cu if a[0] == "sent_cu" else cmd_wu_cu)(a[1])
