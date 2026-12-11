# Vong 12-Q (pcfrac-code, 10/12/2026; vong 13-T 11/12/2026 them PFX_H = nmax | nmean): driver PHIA NGUOI DUNG cho PhaseFieldX 0.4.1 (MIT, Castillon), bai keo
# khe hinh hoc cua ban thao (benchmark_A --notch geom): Q1 nx x nx, AT2, Amor 2D (deviatoric, K = lambda + mu),
# bien dang phang, E = 210000 MPa, nu = 0.3, Gc = 2.7 N/mm, l = 0.01, u_x = 0 day va dinh, u_y = 0 day,
# u_y = 1e-5 * buoc tren dinh (800 buoc toi 0.008).  Thu vien: ma-ngoai/pfx/phasefieldx (sua "# 12Q:" trong
# solver_history.py: PFX_H = goc | dg0, ghi Phi va phan luc).  Bien moi truong: NX, PFX_H, OUT_TAG, MAX_STEPS.
import os, sys, inspect
import numpy as np
from mpi4py import MPI
import dolfinx, basix.ufl, petsc4py
from dolfinx import mesh

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import phasefieldx as pfx  # noqa: E402
from phasefieldx.Element.Phase_Field_Fracture.Input import Input as SimulationPhaseFieldFracture  # noqa: E402  (lop ten Input trong 0.4.1)
from phasefieldx.Element.Phase_Field_Fracture.solver.solver_history import solve  # noqa: E402
from phasefieldx.Boundary.boundary_conditions import bc_x, bc_y  # noqa: E402

comm = MPI.COMM_WORLD
NX = int(os.environ.get("NX", "200"))
TAG = os.environ["OUT_TAG"]
MAX_STEPS = int(os.environ.get("MAX_STEPS", "0"))
DU = 1.0e-5
NSTEP = MAX_STEPS or 800
EPS = 1.0e-8


def slit_mesh(nx):
    """Nhu benchmark_A _geom_build: Q1 nx x nx, nut (i, nx/2), i < nx/2 nhan doi (ban sao y + 1e-8) cho o phia tren."""
    m = nx // 2
    if comm.rank == 0:
        I, J = np.meshgrid(np.arange(nx + 1), np.arange(nx + 1))
        X = np.stack([I.ravel() / nx, J.ravel() / nx], axis=1)
        X = np.concatenate([X, np.stack([np.arange(m) / nx, np.full(m, 0.5 + EPS)], axis=1)]).astype(np.float64)
        nv0 = (nx + 1) ** 2
        ci, cj = np.meshgrid(np.arange(nx), np.arange(nx))
        ci, cj = ci.ravel(), cj.ravel()
        v = lambda i, j: j * (nx + 1) + i
        vt = lambda i, j: np.where((j == m) & (cj == m) & (i < m), nv0 + np.minimum(i, m - 1), v(i, j))
        cells = np.stack([vt(ci, cj), vt(ci + 1, cj), v(ci, cj + 1), v(ci + 1, cj + 1)], axis=1).astype(np.int64)
    else:
        X = np.zeros((0, 2)); cells = np.zeros((0, 4), dtype=np.int64)
    e = basix.ufl.element("Lagrange", "quadrilateral", 1, shape=(2,))
    kw = {"comm": comm, "cells": cells, "x": X,
          "partitioner": mesh.create_cell_partitioner(mesh.GhostMode.shared_facet, 2)}
    prm = list(inspect.signature(mesh.create_mesh).parameters)
    kw[[q for q in prm if q in ("e", "domain", "coordinate_element", "element")][0]] = e
    return mesh.create_mesh(**kw)


msh = slit_mesh(NX)
fdim = 1
msh.topology.create_connectivity(fdim, 2)
f_bot = mesh.locate_entities_boundary(msh, fdim, lambda x: np.isclose(x[1], 0.0))
f_top = mesh.locate_entities_boundary(msh, fdim, lambda x: np.isclose(x[1], 1.0))

V_u = dolfinx.fem.functionspace(msh, ("Lagrange", 1, (2,)))
V_phi = dolfinx.fem.functionspace(msh, ("Lagrange", 1))

bcs = [bc_y(f_bot, V_u, fdim), bc_x(f_bot, V_u, fdim), bc_y(f_top, V_u, fdim), bc_x(f_top, V_u, fdim)]
names = ["bottom_y", "bottom_x", "top", "top_x"]

Data = SimulationPhaseFieldFracture(E=210000.0, nu=0.3, Gc=2.7, l=0.01, degradation="anisotropic",
                                    split_energy="deviatoric", degradation_function="quadratic",
                                    irreversibility="miehe", fatigue=False, k=0.0,
                                    save_solution_xdmf=False, save_solution_vtu=False,
                                    results_folder_name=f"res_{TAG}")


class Dung(Exception):
    pass


_peak = [0.0, -1, 0]


def update_boundary_conditions(bc_list, t):
    # dung khi da qua dinh va F < 0,2 F_max (doc tep tai do solver ghi)
    stop = False
    if comm.rank == 0 and os.path.exists(f"loaddisp_{TAG}.txt"):
        d = np.atleast_2d(np.loadtxt(f"loaddisp_{TAG}.txt"))
        if d.size:
            F = d[:, 1]; k = int(np.argmax(F))
            stop = (k < len(F) - 1) and F[-1] < 0.2 * F[k]
    if comm.bcast(stop, root=0):
        raise Dung()
    val = DU * (t + 1.0)      # buoc dau dat u = 1e-5 (nhu benchmark_A)
    bc_list[2].g.value[...] = petsc4py.PETSc.ScalarType(val)
    return 0.0, val, 0.0


if comm.rank == 0:
    print(f"=== 12Q PhaseFieldX {pfx.__version__} DOLFINx {dolfinx.__version__}  NX={NX}  PFX_H={os.environ.get('PFX_H','goc')}"
          f"  cells={msh.topology.index_map(2).size_global}", flush=True)
    if os.path.exists(f"loaddisp_{TAG}.txt"):
        os.remove(f"loaddisp_{TAG}.txt")
try:
    solve(Data, msh, NSTEP, V_u, V_phi, bc_list_u=bcs, update_boundary_conditions=update_boundary_conditions,
          dt=1.0, path=os.getcwd(), bcs_list_u_names=names, max_stagger_iter=200)
    why = "het tai"
except Dung:
    why = "dung sau dinh (F < 0,2 F_max)"
if comm.rank == 0:
    d = np.atleast_2d(np.loadtxt(f"loaddisp_{TAG}.txt"))
    k = int(np.argmax(d[:, 1]))
    print(f"PEAK LOAD {d[k,1]:.4f} N/mm at u={d[k,0]:.6f} (step {k+1}/{len(d)}); ket thuc: {why}", flush=True)
