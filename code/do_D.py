"""Vong 14-B (22/12/2026): can bang nang luong roi rac va so hang D (co --do-D).

Chi DOC trang thai cua benchmark_A.py, khong sua u, d, H.  Cong don TRONG TUNG VONG so le j -> j+1
(doc/LY-THUYET-4-CAN-BANG-NANG-LUONG.md, muc 2; Pervious-Concrete):

  D     = sum_j int (g(d^j) - g(d^{j+1})) (H^{j+1} - psi0(u^{j+1}))
  D_luu = sum_j int (g(d^j) - g(d^{j+1})) (H^{j+1} - psi0+(u^{j+1}))
  D_tach= -sum_j int (g(d^j) - g(d^{j+1})) psi0-(u^{j+1}),   D = D_luu + D_tach
  A_u   = sum_j int g(d^j) psi0(u^{j+1} - u^j)                >= 0
  A_d   = sum_j [J_H(d^j) - J_H(d^{j+1})],  H = H^{j+1},  J_H = int g(d) H + E_s(d)
  W1    = F^1.du = sum_j a_j(u^{j+1}, vb),  vb = (u^{j+1} - u^j) tren bac tu do Dirichlet
          (chi khac 0 o vong dau)
  rho   = sum_j a_j(u^{j+1}, du - vb)                          (sai so CG)
  dE    = Delta(E_el + E_s) cua buoc,  E_el = int g(d) psi0(u),  E_s = Gc Gamma(d)
  r     = dE - (W1 - A_u - A_d + D)    (= rho + lam tron),     rc = r - rho

Cot phu (cach cu, chi dau va cuoi buoc): Dbuoc = int (g(d_n) - g(d_{n+1}))(H_{n+1} - psi0(u_{n+1})),
Wt = cong hinh thang [a(u_n) + a(u_{n+1})].vb / 2.
"""
import numpy as np
import ufl
from mpi4py import MPI
from dolfinx import fem, la
from dolfinx.fem import Function

_DEG = 6          # Gauss 4x4: du cho psi0 (can 3x3); psi0+ (co abs) cung quy tac
_KHOA = ("W1", "rho", "Au", "Ad", "D", "Dluu", "Dtach", "dE", "r", "Dbuoc", "Wt")


class DoD:
    def __init__(self, comm, domain, V_u, V_d, u, d, H, bc_u, g, sigma0, eps,
                 psi_pos, Gc, ell, c_w, model, qdeg_H):
        if model not in ("AT2", "AT1"):
            raise SystemExit("--do-D chi ho tro AT2 / AT1")
        self.comm, self.u, self.d, self.bc_u = comm, u, d, bc_u
        self.uj, self.dj = Function(V_u), Function(V_d)       # trang thai dau vong
        self.un, self.dn = Function(V_u), Function(V_d)       # trang thai dau buoc
        self.du, self.vb, self.vi = Function(V_u), Function(V_u), Function(V_u)
        dx6 = ufl.dx(metadata={"quadrature_degree": _DEG})
        dxH = ufl.dx if qdeg_H is None else ufl.dx(metadata={"quadrature_degree": qdeg_H})

        def psi0(v):
            return 0.5 * ufl.inner(sigma0(v), eps(v))

        f = fem.form
        Gcw = fem.Constant(domain, float(Gc / c_w))
        self.f_el = f(g(d) * psi0(u) * dx6)
        self.f_es = f(Gcw * ((d ** 2 if model == "AT2" else d) / ell
                             + ell * ufl.inner(ufl.grad(d), ufl.grad(d))) * ufl.dx)

        def bo(dcu):
            k = g(dcu) - g(d)
            return {"DH": f(k * H * dxH), "Dpp": f(k * psi_pos(u) * dx6),
                    "Dp0": f(k * psi0(u) * dx6)}
        self.f_vong, self.f_buoc = bo(self.dj), bo(self.dn)
        self.f_Au = f(g(self.dj) * psi0(self.du) * dx6)
        w = ufl.TestFunction(V_u)

        def luc(dd, uu):
            return f(ufl.inner(g(dd) * sigma0(uu), eps(w)) * ufl.dx)
        self.f_aj = luc(self.dj, u)        # a_j(u^{j+1}, .)
        self.f_an = luc(self.dn, self.un)
        self.f_a1 = luc(d, u)
        self.cum = {k: 0.0 for k in _KHOA}

    def _s(self, form):
        return self.comm.allreduce(fem.assemble_scalar(form), op=MPI.SUM)

    def _vec(self, form):
        b = fem.assemble_vector(form)
        b.scatter_reverse(la.InsertMode.add)
        return b.array

    def _dot(self, a, x):
        V = self.u.function_space
        n = V.dofmap.index_map.size_local * V.dofmap.index_map_bs
        return self.comm.allreduce(float(np.dot(a[:n], x.x.array[:n])), op=MPI.SUM)

    def _tach_bien(self, u0):
        """du = u - u0; vb = du tren bac tu do Dirichlet; vi = du - vb."""
        self.du.x.array[:] = self.u.x.array - u0.x.array
        self.vb.x.array[:] = 0.0
        for bc in self.bc_u:
            idx = bc._cpp_object.dof_indices()[0]
            self.vb.x.array[idx] = self.du.x.array[idx]
        self.vb.x.scatter_forward()
        self.vi.x.array[:] = self.du.x.array - self.vb.x.array

    def truoc(self):
        """Goi TRUOC vong so le dau: u, d la trang thai buoc truoc."""
        self.un.x.array[:] = self.u.x.array
        self.dn.x.array[:] = self.d.x.array
        self.Eel0, self.Es0 = self._s(self.f_el), self._s(self.f_es)
        self.Es_j = self.Es0
        self.b = {k: 0.0 for k in ("W1", "rho", "Au", "Ad", "D", "Dluu", "Dtach")}
        self.minDluu, self.minAd = np.inf, np.inf

    def vong_truoc(self):
        self.uj.x.array[:] = self.u.x.array
        self.dj.x.array[:] = self.d.x.array

    def vong_sau(self):
        """Sau khi giai u, cap nhat H, giai d va cat: mot vong j -> j+1."""
        self._tach_bien(self.uj)
        a = self._vec(self.f_aj)
        t = {k: self._s(fm) for k, fm in self.f_vong.items()}
        Es = self._s(self.f_es)
        Ad = t["DH"] + self.Es_j - Es
        Dluu = t["DH"] - t["Dpp"]
        b = self.b
        b["W1"] += self._dot(a, self.vb)
        b["rho"] += self._dot(a, self.vi)
        b["Au"] += self._s(self.f_Au)
        b["Ad"] += Ad
        b["D"] += t["DH"] - t["Dp0"]
        b["Dluu"] += Dluu
        b["Dtach"] += t["Dpp"] - t["Dp0"]
        self.minDluu, self.minAd = min(self.minDluu, Dluu), min(self.minAd, Ad)
        self.Es_j = Es

    def sau(self, step):
        self._tach_bien(self.un)
        a = 0.5 * (self._vec(self.f_an) + self._vec(self.f_a1))
        t = {k: self._s(fm) for k, fm in self.f_buoc.items()}
        Eel, Es = self._s(self.f_el), self._s(self.f_es)
        b = self.b
        b["dE"] = (Eel - self.Eel0) + (Es - self.Es0)
        b["r"] = b["dE"] - (b["W1"] - b["Au"] - b["Ad"] + b["D"])
        b["Dbuoc"] = t["DH"] - t["Dp0"]
        b["Wt"] = self._dot(a, self.vb)
        for k in _KHOA:
            self.cum[k] += b[k]
        if self.comm.rank == 0:
            s = "  ".join(f"{k} = {b[k]:.10e}" for k in _KHOA)
            c = "  ".join(f"c{k} = {self.cum[k]:.10e}" for k in _KHOA)
            print(f"  DOD step {step:3d}  Eel = {Eel:.10e}  Es = {Es:.10e}  {s}  "
                  f"rc = {b['r'] - b['rho']:.3e}  minDluu = {self.minDluu:.3e}  "
                  f"minAd = {self.minAd:.3e}  {c}", flush=True)

    def luu(self):
        return {"doD_cum": np.array([self.cum[k] for k in _KHOA])}

    def khoi_phuc(self, z):
        if "doD_cum" not in z:
            raise SystemExit("--do-D --resume: diem kiem khong co doD_cum")
        self.cum = dict(zip(_KHOA, (float(v) for v in z["doD_cum"])))
