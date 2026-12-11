"""
benchmark_L.py -- vong 13-X (11/12/2026): tam chu L cua Winkler (L-shaped panel), phase-field,
DOLFINx >= 0.10, CHAY 1 NHAN.  Ghi truoc: ket-qua/2026-12-11-vong13-X/GHI-TRUOC.md.

Hinh hoc (Winkler 2001; Winkler, Hofstetter, Niederwanger 2004; dang dung trong Mang et al. 2020,
arXiv 2003.09459, Hinh 1): [0,500]^2 mm bo goc [250,500]x[0,250].  Canh duoi y = 0 (0 <= x <= 250)
ngam u = 0.  Tai: u_y tang dan tren dai 30 mm o mat duoi canh tay ngang (y = 250, 470 <= x <= 500).
Goc lom (250, 250): noi nut khoi.  Day 100 mm: F (N/mm) * 100 = N.  Bien dang phang, tach Amor.
d = 0 (Dirichlet) voi x >= 400 mm (nhu Mang et al. 2020 Nhan xet 1 / Mesgarnejad et al. 2015):
chan nut gia tai mep dai tai.

Luu H (cung nghia nhu benchmark_A.py; ma sao chep, khong import vi benchmark_A la kich ban):
  dg0      psi+ tai tam phan tu, H trong DG0.
  cg1      noi suy nut ghi de (phan tu ghi sau thang) vao V_d.
  cg1nmax  psi+ tai nut cua TUNG phan tu, max qua phan tu ke, H = max tung nut.
  cg1nmean nhu tren, trung binh so hoc.
Mo hinh: AT2 (Gc = --Gc), WU (Wu 2017, mem tuyen tinh a2 = -0.5, can --ft).
Xuat: loaddisp_<tag>.txt (u_mm, F_N_per_mm, F_kN, dmax_trai, Gamma, stagg), duong_<tag>.npz (toa do
nut, d cuoi), damage_<tag>.xdmf.
"""
import argparse
import numpy as np
import ufl
from mpi4py import MPI
from petsc4py import PETSc
import basix.ufl as _bu
from dolfinx import fem, mesh, io
from dolfinx.fem import functionspace, Function, Constant, dirichletbc, locate_dofs_topological
from dolfinx.fem.petsc import LinearProblem, NonlinearProblem

p = argparse.ArgumentParser()
p.add_argument("--model", choices=["AT2", "WU"], default="AT2")
p.add_argument("--hspace", choices=["dg0", "cg1", "cg1nmax", "cg1nmean"], default="dg0")
p.add_argument("--ell", type=float, default=10.0, help="mm")
p.add_argument("--h", type=float, default=2.5, help="canh o vuong, mm (250/h nguyen)")
p.add_argument("--E", type=float, default=25850.0)
p.add_argument("--nu", type=float, default=0.18)
p.add_argument("--Gc", type=float, default=0.089, help="N/mm")
p.add_argument("--ft", type=float, default=2.7)
p.add_argument("--umax", type=float, default=1.0)
p.add_argument("--steps", type=int, default=500)
p.add_argument("--maxstagg", type=int, default=300)
p.add_argument("--dmaxit", type=int, default=100)
p.add_argument("--xcat", type=float, default=30.0, help="dung khi vet (d>=0.95) toi x <= xcat")
p.add_argument("--fstop", type=float, default=0.25, help="dung khi F < fstop * dinh (13-X bo sung: 0.05)")
p.add_argument("--out", default="L")
args = p.parse_args()
comm = MPI.COMM_WORLD
if comm.size != 1:
    raise SystemExit("benchmark_L.py chi chay 1 nhan")

E0, nu, Gc, ft, ell, h = args.E, args.nu, args.Gc, args.ft, args.ell, args.h
N = int(round(250.0 / h))
if abs(N * h - 250.0) > 1e-9:
    raise SystemExit("250/h phai nguyen")

# ------------------------------------------------------------------ luoi Q1 chu L
n = 2 * N
I, J = np.meshgrid(np.arange(n + 1), np.arange(n + 1))
I, J = I.ravel(), J.ravel()
keep = ~((I > N) & (J < N))                       # nut trong goc bi bo (x > 250, y < 250)
idx = -np.ones((n + 1) * (n + 1), dtype=np.int64)
idx[keep] = np.arange(keep.sum())
X = np.stack([I[keep] * h, J[keep] * h], axis=1).astype(np.float64)
ci, cj = np.meshgrid(np.arange(n), np.arange(n))
ci, cj = ci.ravel(), cj.ravel()
cm = ~((ci >= N) & (cj < N))
ci, cj = ci[cm], cj[cm]
v = lambda i, j: idx[j * (n + 1) + i]
cells = np.stack([v(ci, cj), v(ci + 1, cj), v(ci, cj + 1), v(ci + 1, cj + 1)], axis=1)
assert (cells >= 0).all()
import inspect as _inspect
_e = _bu.element("Lagrange", "quadrilateral", 1, shape=(2,))
_prm = list(_inspect.signature(mesh.create_mesh).parameters)
_kw = {"comm": comm, "cells": cells, "x": X}
_kw[[q for q in _prm if q in ("e", "domain", "coordinate_element", "element")][0]] = _e
domain = mesh.create_mesh(**_kw)
print(f"L-panel: model={args.model} hspace={args.hspace} ell={ell} h={h} h/ell={h/ell:.3f} "
      f"o={len(cells)} nut={len(X)}  E={E0} nu={nu} Gc={Gc} ft={ft}", flush=True)

V_u = functionspace(domain, ("Lagrange", 1, (2,)))
V_d = functionspace(domain, ("Lagrange", 1))
V_H = functionspace(domain, ("DG", 0)) if args.hspace == "dg0" else V_d
u, d, d_old = Function(V_u), Function(V_d, name="damage"), Function(V_d)
H, psi_fn = Function(V_H), Function(V_H)

mu = E0 / (2 * (1 + nu))
lam = E0 * nu / ((1 + nu) * (1 - 2 * nu))          # bien dang phang
K2 = lam + mu
eps = lambda w: ufl.sym(ufl.grad(w))
sigma0 = lambda w: 2.0 * mu * eps(w) + lam * ufl.tr(eps(w)) * ufl.Identity(2)


def psi_pos(w):                                      # Amor, nhu benchmark_A --split amor
    e = eps(w)
    tr_p = 0.5 * (ufl.tr(e) + abs(ufl.tr(e)))
    e_dev = e - ufl.tr(e) / 2.0 * ufl.Identity(2)
    return 0.5 * K2 * tr_p ** 2 + mu * ufl.inner(e_dev, e_dev)


if args.model == "AT2":
    c_w = 2.0
    w = lambda dd: dd ** 2
    g = lambda dd: (1.0 - dd) ** 2 + 1e-7
    g_num = lambda a: (1.0 - a) ** 2 + 1e-7
else:
    a1 = 4.0 * E0 * Gc / (np.pi * ell * ft ** 2)
    a2 = -0.5
    c_w = np.pi
    w = lambda dd: 2.0 * dd - dd ** 2
    g = lambda dd: (1.0 - dd) ** 2 / ((1.0 - dd) ** 2 + a1 * dd * (1.0 + a2 * dd) + 1e-9)
    g_num = lambda a: (1.0 - a) ** 2 / ((1.0 - a) ** 2 + a1 * a * (1.0 + a2 * a) + 1e-9)
    print(f"  Wu: a1 = {a1:.3f}  l_ch = E Gc/ft^2 = {E0*Gc/ft**2:.1f} mm", flush=True)

# ------------------------------------------------------------------ dieu kien bien
fdim = 1
f_bot = mesh.locate_entities_boundary(domain, fdim, lambda x: np.isclose(x[1], 0.0))
f_ld = mesh.locate_entities_boundary(
    domain, fdim, lambda x: np.isclose(x[1], 250.0) & (x[0] >= 470.0 - 1e-9))
V_uy, _ = V_u.sub(1).collapse()
zero2 = Function(V_u)
u_ld = Function(V_uy)
bc_u = [dirichletbc(zero2, locate_dofs_topological(V_u, fdim, f_bot)),
        dirichletbc(u_ld, locate_dofs_topological((V_u.sub(1), V_uy), fdim, f_ld), V_u.sub(1))]
d_zero_dofs = fem.locate_dofs_geometrical(V_d, lambda x: x[0] >= 400.0 - 1e-9)
z_d = Function(V_d)
bc_d = [dirichletbc(z_d, d_zero_dofs)]

a_u = ufl.inner(g(d) * sigma0(ufl.TrialFunction(V_u)), eps(ufl.TestFunction(V_u))) * ufl.dx
L_u = ufl.inner(Constant(domain, PETSc.ScalarType((0.0, 0.0))), ufl.TestFunction(V_u)) * ufl.dx
prob_u = LinearProblem(a_u, L_u, bcs=bc_u, u=u, petsc_options_prefix="u_",
                       petsc_options={"ksp_type": "cg", "pc_type": "hypre", "ksp_rtol": 1e-10})

Gc_c, ell_c = Constant(domain, PETSc.ScalarType(Gc)), Constant(domain, PETSc.ScalarType(ell))
E_dam = (g(d) * H + Gc_c / c_w * (w(d) / ell_c + ell_c * ufl.inner(ufl.grad(d), ufl.grad(d)))) * ufl.dx
F_d = ufl.derivative(E_dam, d, ufl.TestFunction(V_d))
J_d = ufl.derivative(F_d, d, ufl.TrialFunction(V_d))
prob_d = NonlinearProblem(F_d, d, bcs=bc_d, J=J_d, petsc_options_prefix="d_",
                          petsc_options={"snes_type": "vinewtonrsls", "snes_rtol": 1e-8,
                                         "snes_atol": 1e-10, "snes_max_it": args.dmaxit,
                                         "ksp_type": "cg", "pc_type": "hypre", "ksp_rtol": 1e-10})
lb, ub = Function(V_d), Function(V_d)
ub.x.array[:] = 1.0


def solve_damage():
    lb.x.array[:] = d.x.array
    prob_d.solver.setVariableBounds(lb.x.petsc_vec, ub.x.petsc_vec)
    prob_d.solve()
    return prob_d.solver.getConvergedReason()


# ------------------------------------------------------------------ cap nhat psi+ -> V_H
_ip = V_H.element.interpolation_points
_ip = _ip() if callable(_ip) else _ip
psi_expr = fem.Expression(psi_pos(u), _ip)
_nc = domain.topology.index_map(2).size_local
_cells = np.arange(_nc, dtype=np.int32)
_dl = np.asarray(V_d.dofmap.list)[:_nc]
_cnt = np.zeros(len(d.x.array))
np.add.at(_cnt, _dl.ravel(), 1.0)


def psi_update():
    if args.hspace in ("dg0", "cg1"):
        psi_fn.interpolate(psi_expr)                 # cg1: ghi de; dg0: tam phan tu
        return
    val = np.asarray(psi_expr.eval(domain, _cells)).reshape(_nc, -1)
    assert val.shape == _dl.shape
    if args.hspace == "cg1nmax":
        a = np.full(len(psi_fn.x.array), -np.inf)
        np.maximum.at(a, _dl.ravel(), val.ravel())
        psi_fn.x.array[:] = np.where(np.isfinite(a), a, 0.0)
    else:
        a = np.zeros(len(psi_fn.x.array))
        np.add.at(a, _dl.ravel(), val.ravel())
        psi_fn.x.array[:] = a / _cnt


# ------------------------------------------------------------------ phan luc (cong ao)
v_r = Function(V_u)
_one = Function(V_uy)
_one.x.array[:] = 1.0
_bcr = dirichletbc(_one, locate_dofs_topological((V_u.sub(1), V_uy), fdim, f_ld), V_u.sub(1))
_bcr.set(v_r.x.array)                                # DOLFINx >= 0.10 (0.12 bo fem.set_bc)
react = fem.form(ufl.inner(g(d) * sigma0(u), eps(v_r)) * ufl.dx)
Gam = fem.form((1.0 / c_w) * (w(d) / ell_c + ell_c * ufl.inner(ufl.grad(d), ufl.grad(d))) * ufl.dx)

xd = V_d.tabulate_dof_coordinates()[:, :2]
ramp = np.linspace(0.0, args.umax, args.steps + 1)[1:]
hist, nbad = [], 0
for step, ub_ in enumerate(ramp, 1):
    u_ld.x.array[:] = ub_
    for k in range(args.maxstagg):
        prob_u.solve()
        psi_update()
        H.x.array[:] = np.maximum(H.x.array, psi_fn.x.array)
        d_old.x.array[:] = d.x.array
        r = solve_damage()
        d.x.array[:] = np.clip(np.maximum(d.x.array, d_old.x.array), 0.0, 1.0)
        if np.max(np.abs(g_num(d.x.array) - g_num(d_old.x.array))) < 1e-6:
            break
    if r <= 0:
        nbad += 1
    F = fem.assemble_scalar(react)
    cr = d.x.array >= 0.95
    xmin = float(xd[cr, 0].min()) if cr.any() else np.inf
    hist.append((ub_, F, F * 100.0 / 1000.0, xmin, fem.assemble_scalar(Gam), k + 1))
    print(f"  step {step:4d} u = {ub_:.4e}  F = {F:9.4f} N/mm  ({F*0.1:7.4f} kN)  "
          f"x_vet = {xmin:7.2f}  stagg = {k+1}" + ("" if r > 0 else f"  SNES={r}"), flush=True)
    if step % 10 == 0:                               # luu tam (phong khi het gio)
        np.savetxt(f"loaddisp_{args.out}.txt", np.array(hist),
                   header="u_mm F_N_per_mm F_kN(day100mm) x_min_d095 Gamma stagg  (TAM)")
        np.savez(f"duong_{args.out}.npz", x=xd, d=d.x.array.copy(), h=h, ell=ell)
    if xmin <= args.xcat:
        print(f"  vet nut toi x <= {args.xcat} mm -- dung", flush=True)
        break
    _Fs = np.abs(np.array([q[1] for q in hist]))
    if len(_Fs) > 6 and _Fs[-1] < args.fstop * _Fs.max():
        print(f"  F < {100*args.fstop:g} % dinh -- dung", flush=True)
        break

hh = np.array(hist)
np.savetxt(f"loaddisp_{args.out}.txt", hh,
           header="u_mm F_N_per_mm F_kN(day100mm) x_min_d095 Gamma stagg")
np.savez(f"duong_{args.out}.npz", x=xd, d=d.x.array.copy(), h=h, ell=ell)
with io.XDMFFile(comm, f"damage_{args.out}.xdmf", "w") as xf:
    xf.write_mesh(domain)
    xf.write_function(d)
i = int(np.argmax(np.abs(hh[:, 1])))
print("=" * 60)
print(f"  F_max = {abs(hh[i,1]):.4f} N/mm = {abs(hh[i,2]):.4f} kN  tai u = {hh[i,0]:.4e} mm "
      f"(buoc {i+1}/{len(hh)});  SNES hong {nbad}")
print("=" * 60)
