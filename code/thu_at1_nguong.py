"""Vong 12-J: thu nho nguong ung suat AT1.

Thanh keo mot truc dong nhat (ung suat phang, hai mep ben tu do): eps cho truoc, psi0 = E eps^2/2,
H = max(H, psi0).  Giai bai toan hu hong voi DUNG phiem ham cua benchmark_A.py nhanh AT1
(g = (1-d)^2 + 1e-7, w = d, c_w = 8/3, vinewtonrsls, d_old <= d <= 1).
Giai tich: d = max(0, 1 - H_c/H), H_c = 3Gc/(16 ell); sigma = g(d) E eps dat dinh
sigma_c = sqrt(3 E Gc / (8 ell)) dung tai luc khoi phat.
"""
from mpi4py import MPI
from petsc4py import PETSc
import numpy as np, ufl
from dolfinx import fem, mesh
from dolfinx.fem import functionspace, Function, Constant
from dolfinx.fem.petsc import NonlinearProblem

E, Gc, ell = 210000.0, 2.7, 0.01
c_w = 8.0 / 3.0
comm = MPI.COMM_WORLD
dom = mesh.create_unit_square(comm, 8, 8, mesh.CellType.quadrilateral)
V = functionspace(dom, ("Lagrange", 1))
Q = functionspace(dom, ("DG", 0))
d, q = Function(V), ufl.TestFunction(V)
H = Function(Q)
g = lambda x: (1.0 - x) ** 2 + 1e-7
Ed = (g(d) * H + Gc / c_w * (d / ell + ell * ufl.inner(ufl.grad(d), ufl.grad(d)))) * ufl.dx
F = ufl.derivative(Ed, d, q); J = ufl.derivative(F, d, ufl.TrialFunction(V))
prob = NonlinearProblem(F, d, bcs=[], J=J, petsc_options_prefix="d_",
                        petsc_options={"snes_type": "vinewtonrsls", "snes_rtol": 1e-8,
                                       "snes_atol": 1e-10, "snes_max_it": 40,
                                       "ksp_type": "cg", "pc_type": "hypre", "ksp_rtol": 1e-10})
lb, ub = Function(V), Function(V); ub.x.array[:] = 1.0
Hc = 3 * Gc / (16 * ell); sc = np.sqrt(3 * E * Gc / (8 * ell)); ec = sc / E
smax, emax_sig, d_below, derr = 0.0, 0.0, 0.0, 0.0
for eps in np.linspace(0, 1.5 * ec, 601)[1:]:
    H.x.array[:] = np.maximum(H.x.array, 0.5 * E * eps ** 2)
    lb.x.array[:] = d.x.array
    prob.solver.setVariableBounds(lb.x.petsc_vec, ub.x.petsc_vec)
    prob.solve()
    dm = comm.allreduce(d.x.array.max(), op=MPI.MAX)
    dn = comm.allreduce(d.x.array.min(), op=MPI.MIN)
    Hn = 0.5 * E * eps ** 2
    da = max(0.0, 1 - Hc / Hn)
    if Hn < Hc: d_below = max(d_below, dm)
    derr = max(derr, abs(dm - da), abs(dn - da))
    s = g(dm) * E * eps
    if s > smax: smax, emax_sig = s, eps
e = (smax - sc) / sc
if comm.rank == 0:
    print(f"AT1-NGUONG sigma_c giai tich = {sc:.4f} MPa ; sigma_peak so = {smax:.4f} MPa tai eps/eps_c = {emax_sig/ec:.4f}")
    print(f"AT1-NGUONG e = {100*e:+.4f} % ; max d duoi nguong = {d_below:.3e} ; max|d - d_giai_tich| = {derr:.3e}")
    print("AT1-NGUONG PHAN QUYET:", "KHOP" if abs(e) < 0.02 and d_below < 1e-6 and derr < 1e-3 else
          ("LECH" if abs(e) > 0.05 else "LAN"))
