"""C3: benchmark_A.py + tách A_H = phần cột nút x = 0.5 + phần còn lại (ghi tách_cot.csv).
Dùng: PCFRAC=<thư mục code của pcfrac-code> python chay_AH.py <tham số benchmark_A.py ... --do-B DIR>"""
import os, runpy, sys
import numpy as np
from dolfinx import fem

code = os.environ["PCFRAC"]
sys.path.insert(0, code)
import vong11B

goc_buoc = vong11B.ChanDoanB.buoc


def buoc(self, step, ubar, F):
    if not hasattr(self, "_cot"):
        self._cot = np.abs(self.X[:, 0] - 0.5) < 0.5 * self.h
        self._Hc = fem.Function(self.H.function_space)
        dx = vong11B.ufl.dx(metadata={"quadrature_degree": 2})
        self._f = [fem.form(self._Hc * c * dx) for c in (self.chiT, self.chiB)]
    self._Hc.x.array[:] = np.where(self._cot, self.H.x.array, 0.0)
    Tc, Bc = (self.comm.allreduce(fem.assemble_scalar(f)) for f in self._f)
    AH, T, B = self._A("H")
    # tự kiểm: phần cột + phần còn lại = A_H
    assert abs((Tc - Bc) / (T + B) + ((T - Tc) - (B - Bc)) / (T + B) - AH) < 1e-12
    p = os.path.join(self.out, "tach_cot.csv")
    if step == 1:
        open(p, "w").write("buoc,u_mm,F,A_H,A_cot,A_con,A_psiS,A_psiU,T,B,T_cot,B_cot,Hcot_max,d_mui\n")
    mui = (np.abs(self.X[:, 0] - 0.5) < 0.5 * self.h) & (np.abs(self.X[:, 1] - 0.5) < 0.5 * self.h)
    with open(p, "a") as f:
        f.write(",".join(f"{v:.9g}" for v in (
            step, ubar, F, AH, (Tc - Bc) / (T + B), ((T - Tc) - (B - Bc)) / (T + B),
            self._A("psiS")[0], self._A("psiU")[0], T, B, Tc, Bc,
            self._Hc.x.array.max(), self.d.x.array[mui].max())) + "\n")
    return goc_buoc(self, step, ubar, F)


vong11B.ChanDoanB.buoc = buoc
sys.argv[0] = os.path.join(code, "benchmark_A.py")
runpy.run_path(sys.argv[0], run_name="__main__")
