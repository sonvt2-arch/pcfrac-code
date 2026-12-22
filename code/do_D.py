"""Vong 14-B (22/12/2026): can bang nang luong roi rac va so hang D (co --do-D).

Chi DOC trang thai cua benchmark_A.py, khong sua u, d, H.  Moi buoc tai n -> n+1:

  E_el = int g(d) psi0(u),  psi0 = sigma0:eps/2  (nang luong toan phan, dang lai)
  E_s  = Gc Gamma(d)
  dW   = cong ngoai hinh thang tu phan luc: [a_n(u_n, vb) + a_{n+1}(u_{n+1}, vb)]/2,
         vb = (u_{n+1} - u_n) tren bac tu do Dirichlet, 0 noi khac
  D_luu  = int 2(1-d) (H - psi0+) dd      (d, H, u cuoi buoc; dd = d_{n+1} - d_n)
  D_tach = -int 2(1-d) psi0- dd,          psi0- = psi0 - psi0+
  r      = dE_el + dE_s - dW - (D_luu + D_tach)       (phan du cua P = dE/dt - D)

Dang thuc roi rac CHINH XAC (dung de kiem so sach, rc = 0 toi sai so lam tron):
  dE_el + dE_s - (dW + rho) = D_H - D_psi* - R + kappa,
  D_H    = int 2(1-d) H dd (cung cau phuong voi so hang g(d)H cua dang hu hong)
  D_psi* = int 2(1-d) psi* dd,  psi* = sigma0(u_n):eps(u_{n+1})/2
  R      = int psi* dd^2 + Q_s(dd) >= 0 khi psi* >= 0   (sai so buoc tai, Euler lui)
  kappa  = <F_d(d_{n+1}, H_{n+1}), dd>                  (lech dung cua bai hu hong)
  rho    = [a_n(u_n, du - vb) + a_{n+1}(u_{n+1}, du - vb)]/2   (lech can bang)
"""
import numpy as np
import ufl
from mpi4py import MPI
from dolfinx import fem, la
from dolfinx.fem import Function

_DEG = 8                       # cau phuong du bac cho psi0 (da thuc) va psi0+ (co abs)
_KHOA = ("W", "Dluu", "Dtach", "R", "rho", "kappa", "r")


class DoD:
    def __init__(self, comm, domain, V_u, V_d, u, d, H, F_d, bc_u, g, sigma0, eps,
                 psi_pos, Gc, ell, c_w, model, qdeg_H):
        if model not in ("AT2", "AT1"):
            raise SystemExit("--do-D chi ho tro AT2 / AT1")
        self.comm, self.u, self.d, self.bc_u = comm, u, d, bc_u
        self.up, self.dp, self.dd = Function(V_u), Function(V_d), Function(V_d)
        self.du, self.vb, self.vi = Function(V_u), Function(V_u), Function(V_u)
        up, dp, dd = self.up, self.dp, self.dd
        dx8 = ufl.dx(metadata={"quadrature_degree": _DEG})
        dxH = ufl.dx if qdeg_H is None else ufl.dx(metadata={"quadrature_degree": qdeg_H})

        def psi0(v):
            return 0.5 * ufl.inner(sigma0(v), eps(v))

        ps = 0.5 * ufl.inner(sigma0(up), eps(u))
        k = 2.0 * (1.0 - d) * dd
        Gcw = fem.Constant(domain, float(Gc / c_w))
        qw = 1.0 if model == "AT2" else 0.0
        f = lambda e: fem.form(e)
        self.f_el = f(g(d) * psi0(u) * ufl.dx)
        self.f_es = f(Gcw * ((d ** 2 if model == "AT2" else d) / ell
                             + ell * ufl.inner(ufl.grad(d), ufl.grad(d))) * ufl.dx)
        self.f = {"DH": f(k * H * dxH), "Dpp": f(k * psi_pos(u) * dx8),
                  "Dp0": f(k * psi0(u) * dx8), "Dps": f(k * ps * dx8),
                  "R": f(ps * dd ** 2 * dx8
                         + Gcw * (qw * dd ** 2 / ell
                                  + ell * ufl.inner(ufl.grad(dd), ufl.grad(dd))) * ufl.dx)}
        w = ufl.TestFunction(V_u)
        self.f_an = f(ufl.inner(g(dp) * sigma0(up), eps(w)) * ufl.dx)
        self.f_a1 = f(ufl.inner(g(d) * sigma0(u), eps(w)) * ufl.dx)
        self.f_Fd = f(F_d)
        self.cum = {k_: 0.0 for k_ in _KHOA}

    def _s(self, form):
        return self.comm.allreduce(fem.assemble_scalar(form), op=MPI.SUM)

    def _vec(self, form):
        b = fem.assemble_vector(form)
        b.scatter_reverse(la.InsertMode.add)
        return b.array

    def _dot(self, a, x, V):
        n = V.dofmap.index_map.size_local * V.dofmap.index_map_bs
        return self.comm.allreduce(float(np.dot(a[:n], x.x.array[:n])), op=MPI.SUM)

    def truoc(self):
        """Goi TRUOC vong so le: u, d la trang thai buoc truoc."""
        self.up.x.array[:] = self.u.x.array
        self.dp.x.array[:] = self.d.x.array
        self.Eel0, self.Es0 = self._s(self.f_el), self._s(self.f_es)

    def sau(self, step):
        u, d = self.u, self.d
        self.dd.x.array[:] = d.x.array - self.dp.x.array
        self.du.x.array[:] = u.x.array - self.up.x.array
        self.vb.x.array[:] = 0.0
        for bc in self.bc_u:
            idx = bc._cpp_object.dof_indices()[0]
            self.vb.x.array[idx] = self.du.x.array[idx]
        self.vb.x.scatter_forward()
        self.vi.x.array[:] = self.du.x.array - self.vb.x.array
        a = 0.5 * (self._vec(self.f_an) + self._vec(self.f_a1))
        V_u = u.function_space
        dW = self._dot(a, self.vb, V_u)
        rho = self._dot(a, self.vi, V_u)
        kappa = self._dot(self._vec(self.f_Fd), self.dd, d.function_space)
        t = {k: self._s(fm) for k, fm in self.f.items()}
        Eel, Es = self._s(self.f_el), self._s(self.f_es)
        dEel, dEs = Eel - self.Eel0, Es - self.Es0
        Dluu = t["DH"] - t["Dpp"]
        Dtach = -(t["Dp0"] - t["Dpp"])
        r = dEel + dEs - dW - Dluu - Dtach
        rc = dEel + dEs - (dW + rho) - (t["DH"] - t["Dps"] - t["R"]) - kappa
        for k, v in zip(_KHOA, (dW, Dluu, Dtach, t["R"], rho, kappa, r)):
            self.cum[k] += v
        if self.comm.rank == 0:
            c = self.cum
            print(f"  DOD step {step:3d}  Eel = {Eel:.10e}  Es = {Es:.10e}  dW = {dW:.10e}  "
                  f"Dluu = {Dluu:.10e}  Dtach = {Dtach:.10e}  R = {t['R']:.10e}  "
                  f"rho = {rho:.10e}  kappa = {kappa:.10e}  r = {r:.10e}  rc = {rc:.3e}  "
                  f"cW = {c['W']:.10e}  cDluu = {c['Dluu']:.10e}  cDtach = {c['Dtach']:.10e}  "
                  f"cR = {c['R']:.10e}  crho = {c['rho']:.10e}  ckappa = {c['kappa']:.10e}  "
                  f"cr = {c['r']:.10e}", flush=True)

    def luu(self):
        return {"doD_cum": np.array([self.cum[k] for k in _KHOA])}

    def khoi_phuc(self, z):
        if "doD_cum" not in z:
            raise SystemExit("--do-D --resume: diem kiem khong co doD_cum")
        self.cum = dict(zip(_KHOA, (float(v) for v in z["doD_cum"])))
