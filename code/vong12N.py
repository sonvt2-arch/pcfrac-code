"""Vong 12-N (10/12/2026): bac hoi tu cap TOAN TU cua 8 so do luu H, truong dong bang.

Khong giai phase-field.  u_h = noi suy Q1 cua truong giai tich (T1 tron, T2 Williams mode I
tai (0.5, 0.5), khe hinh hoc), roi psi+ luu theo tung so do -- CHEP NGUYEN lenh cua
benchmark_A.py (psi_pos Amor, fem.Expression tai diem noi suy, max/mean qua phan tu, chieu
L2, cg1avg, quad, dg1nut, cg1 ghi de; luoi khe = _geom_build).  Khong sua benchmark_A.py.
Chay 1 nhan.  Ket qua: JSON.  Xem ket-qua/2026-12-10-vong12-N/GHI-TRUOC.md.
"""
import argparse
import json
import time
import inspect as _inspect

import numpy as np
import ufl
from mpi4py import MPI
import dolfinx
from dolfinx import fem, mesh
from dolfinx.fem import functionspace, Function
from dolfinx.fem.petsc import LinearProblem
import basix
import basix.ufl

p = argparse.ArgumentParser()
p.add_argument("--t1", default="25,50,100,200,400,800")
p.add_argument("--t2", default="50,100,200,400,800")
p.add_argument("--out", default="vong12N.json")
args = p.parse_args()

comm = MPI.COMM_WORLD
assert comm.size == 1, "vong12N chay 1 nhan"
E0, nu = 210000.0, 0.3
mu = E0 / (2 * (1 + nu))
lam = E0 * nu / ((1 + nu) * (1 - 2 * nu))      # bien dang phang (nhu benchmark_A.py)
K2 = lam + mu
kap = 3.0 - 4.0 * nu
_GEOM_EPS = 1.0e-8
_QDEG = 2
TIP = np.array([0.5, 0.5])
BOX = (0.5, 0.54, 0.46, 0.54)                    # 4 ell, ell = 0.01 (nhu 11-J)
SCHEMES = ["dg0", "quad", "cg1", "cg1nmax", "cg1nmean", "cg1l2", "cg1avg", "dg1nut"]


# ----------------------------------------------------------------- truong giai tich
def psi_np(exx, eyy, exy):
    tr = exx + eyy
    trp = np.maximum(tr, 0.0)
    dxx, dyy = exx - tr / 2, eyy - tr / 2
    return 0.5 * K2 * trp ** 2 + mu * (dxx ** 2 + dyy ** 2 + 2 * exy ** 2)


def t1_u(x, y):
    return (1e-3 * (x + 0.2 * np.sin(np.pi * x) * np.cos(np.pi * y)),
            1e-3 * (0.5 * y + 0.1 * np.cos(np.pi * x) * np.sin(np.pi * y)))


def t1_eps(x, y):
    s, c = np.sin, np.cos
    a = 1e-3 * (1 + 0.2 * np.pi * c(np.pi * x) * c(np.pi * y))
    b = 1e-3 * (-0.2 * np.pi * s(np.pi * x) * s(np.pi * y))
    cc = 1e-3 * (-0.1 * np.pi * s(np.pi * x) * s(np.pi * y))
    d = 1e-3 * (0.5 + 0.1 * np.pi * c(np.pi * x) * c(np.pi * y))
    return a, d, 0.5 * (b + cc)


def _polar(x, y, lower_on_face=False):
    dx, dy = x - TIP[0], y - TIP[1]
    r = np.hypot(dx, dy)
    th = np.arctan2(dy, dx)
    if lower_on_face:   # nut goc tren mat khe (y = 0.5 dung) thuoc mat duoi: theta = -pi
        th = np.where((np.abs(dy) < 0.5 * _GEOM_EPS) & (dx < 0), -np.pi, th)
    return r, th


def t2_u_polar(r, th):
    f = 1.0 / (2 * mu) * np.sqrt(r / (2 * np.pi))
    return (f * np.cos(th / 2) * (kap - 1 + 2 * np.sin(th / 2) ** 2),
            f * np.sin(th / 2) * (kap + 1 - 2 * np.cos(th / 2) ** 2))


def t2_u(x, y):
    r, th = _polar(x, y, lower_on_face=True)
    return t2_u_polar(r, th)


def t2_eps_polar(r, th):
    f = 1.0 / np.sqrt(2 * np.pi * r)
    c, s, s3, c3 = np.cos(th / 2), np.sin(th / 2), np.sin(1.5 * th), np.cos(1.5 * th)
    sxx, syy, sxy = f * c * (1 - s * s3), f * c * (1 + s * s3), f * c * s * c3
    tre = (sxx + syy) / (2 * (lam + mu))
    return (sxx - lam * tre) / (2 * mu), (syy - lam * tre) / (2 * mu), sxy / (2 * mu)


def t2_eps(x, y):
    r, th = _polar(x, y)
    return t2_eps_polar(r, th)


FIELDS = {"T1": (t1_u, t1_eps), "T2": (t2_u, t2_eps)}


def tu_kiem():
    out = {}
    pts = {"T1": [(0.13, 0.77), (0.5, 0.5), (0.91, 0.2), (0.3, 0.31), (0.66, 0.05)],
           "T2": [(0.53, 0.52), (0.45, 0.6), (0.7, 0.3), (0.2, 0.45), (0.51, 0.499)]}
    for k, (uf, ef) in FIELDS.items():
        worst = 0.0
        for (x, y) in pts[k]:
            hh = 1e-6
            ux1, uy1 = uf(np.array([x + hh]), np.array([y]))
            ux0, uy0 = uf(np.array([x - hh]), np.array([y]))
            vx1, vy1 = uf(np.array([x]), np.array([y + hh]))
            vx0, vy0 = uf(np.array([x]), np.array([y - hh]))
            fd = np.array([(ux1 - ux0)[0], (vy1 - vy0)[0],
                           0.5 * ((vx1 - vx0)[0] + (uy1 - uy0)[0])]) / (2 * hh)
            ex = np.array([v[0] for v in ef(np.array([x]), np.array([y]))])
            worst = max(worst, np.max(np.abs(fd - ex)) / np.max(np.abs(ex)))
        out[k] = worst
        if worst > 1e-5:
            raise SystemExit(f"TU KIEM {k}: eps chinh xac lech sai phan {worst:.2e}")
    return out


def int_psi_box_exact(field):
    x0, x1, y0, y1 = BOX
    if field == "T2":   # psi = g(theta)/r  =>  int = int g(theta) R(theta) dtheta
        tot = 0.0
        gx, gw = np.polynomial.legendre.leggauss(400)
        for a, b in [(-np.pi / 2, -np.pi / 4), (-np.pi / 4, np.pi / 4), (np.pi / 4, np.pi / 2)]:
            th = 0.5 * (b - a) * gx + 0.5 * (a + b)
            w = 0.5 * (b - a) * gw
            g = psi_np(*t2_eps_polar(np.ones_like(th), th))
            R = np.minimum((x1 - x0) / np.maximum(np.cos(th), 1e-300),
                           (y1 - TIP[1]) / np.maximum(np.abs(np.sin(th)), 1e-300))
            tot += np.sum(w * g * R)
        return float(tot)
    gx, gw = np.polynomial.legendre.leggauss(60)
    X = 0.5 * (x1 - x0) * gx + 0.5 * (x0 + x1)
    Y = 0.5 * (y1 - y0) * gx + 0.5 * (y0 + y1)
    XX, YY = np.meshgrid(X, Y, indexing="ij")
    W = np.outer(gw, gw) * 0.25 * (x1 - x0) * (y1 - y0)
    return float(np.sum(W * psi_np(*t1_eps(XX, YY))))


# ----------------------------------------------------------------- luoi (chep _geom_build)
def geom_build(nx):
    m = nx // 2
    I, J = np.meshgrid(np.arange(nx + 1), np.arange(nx + 1))
    X = np.stack([I.ravel() / nx, J.ravel() / nx], axis=1).astype(np.float64)
    Xd = np.stack([np.arange(m) / nx, np.full(m, 0.5 + _GEOM_EPS)], axis=1)
    X = np.concatenate([X, Xd]).astype(np.float64)
    nv0 = (nx + 1) ** 2
    ci, cj = np.meshgrid(np.arange(nx), np.arange(nx))
    ci, cj = ci.ravel(), cj.ravel()
    v = lambda i, j: j * (nx + 1) + i

    def vt(i, j):
        return np.where((j == m) & (cj == m) & (i < m), nv0 + np.minimum(i, m - 1), v(i, j))
    cells = np.stack([vt(ci, cj), vt(ci + 1, cj), v(ci, cj + 1), v(ci + 1, cj + 1)],
                     axis=1).astype(np.int64)
    e = basix.ufl.element("Lagrange", "quadrilateral", 1, shape=(2,))
    part = mesh.create_cell_partitioner(mesh.GhostMode.shared_facet, 2)
    prm = list(_inspect.signature(mesh.create_mesh).parameters)
    kw = {"comm": comm, "cells": cells, "x": X, "partitioner": part}
    kw[[q for q in prm if q in ("e", "domain", "coordinate_element", "element")][0]] = e
    return mesh.create_mesh(**kw)


# ----------------------------------------------------------------- so do luu (chep benchmark_A.py)
def eps(v):
    return ufl.sym(ufl.grad(v))


def psi_pos(v):
    e = eps(v)
    tr_p = 0.5 * (ufl.tr(e) + abs(ufl.tr(e)))
    e_dev = e - ufl.tr(e) / 2.0 * ufl.Identity(2)
    return 0.5 * K2 * tr_p ** 2 + mu * ufl.inner(e_dev, e_dev)


def _ipts(V):
    ip = V.element.interpolation_points
    return ip() if callable(ip) else ip


def luu(domain, u, V_d, V0, hs, QPTS):
    from dolfinx import la as _la
    if hs == "dg0":
        V_H = functionspace(domain, ("DG", 0))
    elif hs == "dg1nut":
        V_H = functionspace(domain, ("DG", 1))
    elif hs == "quad":
        V_H = functionspace(domain, basix.ufl.quadrature_element(
            domain.topology.cell_name(), value_shape=(), degree=_QDEG))
    else:
        V_H = V_d
    H = Function(V_H)
    psi_fn = Function(V_H)
    psi_expr = fem.Expression(psi_pos(u), QPTS if hs == "quad" else _ipts(V_H))
    ncl = domain.topology.index_map(domain.topology.dim).size_local
    if hs in ("cg1nmax", "cg1nmean"):
        cells = np.arange(ncl, dtype=np.int32)
        dl = np.asarray(V_d.dofmap.list)[:ncl]
        nown = V_d.dofmap.index_map.size_local
        vv = np.asarray(psi_expr.eval(domain, cells)).reshape(ncl, -1)
        assert vv.shape == dl.shape
        if hs == "cg1nmax":
            a = np.full(len(psi_fn.x.array), -np.inf)
            np.maximum.at(a, dl.ravel(), vv.ravel())
            loc = a[:nown]
            psi_fn.x.array[:nown] = np.where(np.isfinite(loc), loc, 0.0)
        else:
            cnt = Function(V_d)
            cnt.x.array[:] = 0.0
            np.add.at(cnt.x.array, dl.ravel(), 1.0)
            cnt.x.scatter_reverse(_la.InsertMode.add)
            cnt.x.scatter_forward()
            psi_fn.x.array[:] = 0.0
            np.add.at(psi_fn.x.array, dl.ravel(), vv.ravel())
            psi_fn.x.scatter_reverse(_la.InsertMode.add)
            psi_fn.x.array[:nown] /= cnt.x.array[:nown]
        psi_fn.x.scatter_forward()
    elif hs == "cg1l2":
        pq = ufl.TestFunction(V_d)
        prob = LinearProblem(
            ufl.inner(ufl.TrialFunction(V_d), pq) * ufl.dx,
            ufl.inner(psi_pos(u), pq) * ufl.dx(metadata={"quadrature_degree": _QDEG}),
            bcs=[], u=psi_fn, petsc_options_prefix="P_",
            petsc_options={"ksp_type": "cg", "pc_type": "jacobi", "ksp_rtol": 1e-12})
        prob.solve()
    elif hs == "cg1avg":
        psi0_expr = fem.Expression(psi_pos(u), _ipts(V0))
        psi0 = Function(V0)
        dlv = np.asarray(V_d.dofmap.list)[:ncl]
        c0 = np.asarray(V0.dofmap.list)[:ncl, 0]
        area = fem.assemble_vector(fem.form(ufl.TestFunction(V0) * ufl.dx)).array[c0].copy()
        num, den = Function(V_d), Function(V_d)
        den.x.array[:] = 0.0
        np.add.at(den.x.array, dlv.ravel(), np.repeat(area, dlv.shape[1]))
        den.x.scatter_reverse(_la.InsertMode.add)
        den.x.scatter_forward()
        psi0.interpolate(psi0_expr)
        num.x.array[:] = 0.0
        np.add.at(num.x.array, dlv.ravel(), np.repeat(area * psi0.x.array[c0], dlv.shape[1]))
        num.x.scatter_reverse(_la.InsertMode.add)
        num.x.scatter_forward()
        psi_fn.x.array[:] = num.x.array / den.x.array
    else:   # dg0, quad, cg1 (ghi de), dg1nut
        psi_fn.interpolate(psi_expr)
    H.x.array[:] = np.maximum(0.0, psi_fn.x.array)     # H0 = 0, mot lan max(H, psi)
    return H, V_H


# ----------------------------------------------------------------- do
def tensor_gauss(n):
    g, w = np.polynomial.legendre.leggauss(n)
    g, w = 0.5 * (g + 1), 0.5 * w
    P = np.array([[a, b] for a in g for b in g])
    W = np.array([wa * wb for wa in w for wb in w])
    return P, W


def graded(n, levels):
    """Diem/trong so tren [0,1]^2 chia luy tien ve goc (0,0)."""
    P0, W0 = tensor_gauss(n)
    Ps, Ws = [], []
    s = 1.0
    for _ in range(levels):
        hs = s / 2
        for o in [(hs, 0.0), (0.0, hs), (hs, hs)]:
            Ps.append(np.array(o) + hs * P0)
            Ws.append(hs * hs * W0)
        s = hs
    Ps.append(s * P0)
    Ws.append(s * s * W0)
    return np.concatenate(Ps), np.concatenate(Ws)


def eval_H(H, hs, domain, P, cells, QPTS):
    if hs == "quad":
        assert P is QPTS
        dl = np.asarray(H.function_space.dofmap.list)[cells]
        return H.x.array[dl]
    return np.asarray(fem.Expression(H, P).eval(domain, cells)).reshape(len(cells), -1)


def xyz(domain, P, cells):
    ex = fem.Expression(ufl.SpatialCoordinate(domain), P)
    return np.asarray(ex.eval(domain, cells)).reshape(len(cells), -1, 2)


def chay(field, nx):
    t0 = time.time()
    uf, ef = FIELDS[field]
    if field == "T2":
        domain = geom_build(nx)
    else:
        domain = mesh.create_unit_square(comm, nx, nx, mesh.CellType.quadrilateral)
    h = 1.0 / nx
    QPTS, QW = basix.make_quadrature(basix.CellType[domain.topology.cell_name()], _QDEG)
    QPTS = np.asarray(QPTS)
    QW = np.asarray(QW)
    V_u = functionspace(domain, ("Lagrange", 1, (2,)))
    V_d = functionspace(domain, ("Lagrange", 1))
    V0 = functionspace(domain, ("DG", 0))
    u = Function(V_u)
    u.interpolate(lambda x: np.stack(uf(x[0], x[1])))
    ncl = domain.topology.index_map(2).size_local
    allc = np.arange(ncl, dtype=np.int32)
    # o chua dau khe (T2) va goc tham chieu cua dau khe trong o
    gx = domain.geometry.x[:, :2]
    gdm = np.asarray(domain.geometry.dofmap)[:ncl]
    attip = np.hypot(gx[gdm][..., 0] - 0.5, gx[gdm][..., 1] - 0.5) < 1e-12
    tipc = np.nonzero(attip.any(axis=1))[0].astype(np.int32) if field == "T2" else np.zeros(0, np.int32)
    other = np.setdiff1d(allc, tipc).astype(np.int32)
    P4, W4 = tensor_gauss(4)
    Pg, Wg = graded(4, 12)
    corners = np.array([[0, 0], [1, 0], [0, 1], [1, 1]], float)
    # diem 2x2 cua moi o (cho hop, diem gan dau khe, quad)
    X2 = xyz(domain, QPTS, allc)
    cen = X2.mean(axis=1)
    x0, x1, y0, y1 = BOX
    aligned = abs(0.04 * nx - round(0.04 * nx)) < 1e-9
    inbox = np.nonzero((cen[:, 0] > x0) & (cen[:, 0] < x1) & (cen[:, 1] > y0) & (cen[:, 1] < y1))[0]
    cstar = int(np.argmin(np.hypot(cen[:, 0] - (0.5 + h / 2), cen[:, 1] - (0.5 + h / 2))))
    qstar = int(np.argmin(np.hypot(X2[cstar, :, 0] - 0.5, X2[cstar, :, 1] - 0.5)))
    xs = X2[cstar, qstar]
    psi_star = float(psi_np(*ef(np.array([xs[0]]), np.array([xs[1]])))[0])
    Iex = int_psi_box_exact(field)
    # psi chinh xac tai diem danh gia
    X4 = xyz(domain, P4, other)
    psi4 = psi_np(*ef(X4[..., 0], X4[..., 1]))
    psi2 = psi_np(*ef(X2[..., 0], X2[..., 1]))
    tipdat = []
    for c in tipc:
        k = int(np.nonzero(attip[c])[0][0])
        cr = corners[k]
        sg = np.where(cr > 0.5, -1.0, 1.0)
        Pc = cr + sg * Pg
        Xc = xyz(domain, Pc, np.array([c], np.int32))[0]
        tipdat.append((c, Pc, Xc, psi_np(*ef(Xc[:, 0], Xc[:, 1]))))
    far4 = np.hypot(X4[..., 0] - 0.5, X4[..., 1] - 0.5) >= 0.1
    far2 = np.hypot(X2[..., 0] - 0.5, X2[..., 1] - 0.5) >= 0.1
    res = {"nx": nx, "h": h, "int_psi_box_exact": Iex, "x_star": xs.tolist(), "psi_star": psi_star,
           "n_tip_cells": int(len(tipc)), "box_aligned": bool(aligned), "n_box_cells": int(len(inbox)),
           "schemes": {}}
    w2 = QW * h * h
    for hs in SCHEMES:
        H, V_H = luu(domain, u, V_d, V0, hs, QPTS)
        H2 = eval_H(H, hs, domain, QPTS, allc, QPTS)
        Ibox = float(np.sum(H2[inbox] * w2)) if aligned else float("nan")
        Hs = float(H2[cstar, qstar])
        if hs == "quad":
            d, ps, w, fm = H2 - psi2, psi2, np.broadcast_to(w2, psi2.shape), far2
        else:
            H4 = eval_H(H, hs, domain, P4, other, QPTS)
            d = H4 - psi4
            ps = psi4
            w = np.broadcast_to(W4 * h * h, psi4.shape)
            fm = far4
        L1n, L1d = np.sum(w * np.abs(d)), np.sum(w * np.abs(ps))
        L2n, L2d = np.sum(w * d * d), np.sum(w * ps * ps)
        Lin, Lid = np.max(np.abs(d)), np.max(ps)
        fL2n, fL2d = np.sum((w * d * d)[fm]), np.sum((w * ps * ps)[fm])
        fLin, fLid = np.max(np.abs(d[fm])), np.max(ps[fm])
        if hs != "quad":
            for (c, Pc, Xc, pc) in tipdat:
                Hc = eval_H(H, hs, domain, Pc, np.array([c], np.int32), QPTS)[0]
                wc = Wg * h * h
                L1n += np.sum(wc * np.abs(Hc - pc))
                L1d += np.sum(wc * np.abs(pc))
        r = {"int_box": Ibox, "e_int": (Ibox - Iex) / Iex,
             "H_star": Hs, "e_star": (Hs - psi_star) / psi_star,
             "L1": float(L1n / L1d), "frac_H_ge_psi": float(np.mean(d >= 0))}
        if field == "T1":
            r.update({"L2": float(np.sqrt(L2n / L2d)), "Linf": float(Lin / Lid)})
        r.update({"L2_far": float(np.sqrt(fL2n / fL2d)), "Linf_far": float(fLin / fLid)})
        res["schemes"][hs] = r
        print(f"  {field} nx{nx} {hs:9s} e_int={r['e_int']:+.4e} e_star={r['e_star']:+.4e} "
              f"L1={r['L1']:.3e} L2far={r['L2_far']:.3e}", flush=True)
    res["giay"] = time.time() - t0
    return res


if __name__ == "__main__":
    out = {"dolfinx": dolfinx.__version__, "tu_kiem": tu_kiem(),
           "int_psi_box_exact": {k: int_psi_box_exact(k) for k in FIELDS}, "T1": [], "T2": []}
    print("TU KIEM", out["tu_kiem"], "INT BOX", out["int_psi_box_exact"], flush=True)
    for field, lst in (("T2", args.t2), ("T1", args.t1)):
        for nx in [int(s) for s in lst.split(",") if s]:
            out[field].append(chay(field, nx))
            with open(args.out, "w") as f:
                json.dump(out, f, indent=1)
    print("XONG", flush=True)
