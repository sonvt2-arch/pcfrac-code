"""SENT khe hinh hoc. python3 sent.py cach ell/h ell [khe_hong] [L_mui+ (ell)]; F tren F_Griffith = 645.36 N/mm."""
import sys, time, numpy as np
from pf2d import PF, truc, tim_toi_han
cach, n, ell = sys.argv[1], int(sys.argv[2]), float(sys.argv[3]); hong = len(sys.argv) > 4 and sys.argv[4] == '1'
Lp = float(sys.argv[5]) if len(sys.argv) > 5 else 6.
h = ell / n; X = truc(0, 1, .5, h, 3 * ell, Lp * ell, hmax=.03); Y = truc(.5, 1, .5, h, 0, 3 * ell, hmax=.03)
s = PF(X, Y, .5, 210e3, .3, 2.7, ell, cach, khe_hong=hong)
top = s.xy[:, 1] > 1 - 1e-9; fix = np.zeros(2 * s.nn, bool); val = np.zeros(2 * s.nn)
fix[1::2] = s.lk | top; fix[0::2] = top; t0 = time.time()
def dat(v):
    val[1::2][top] = v / 2; return fix, val[fix]
v, F, k, tran = tim_toi_han(s, dat, lambda s: s.mui() > .5 + 3 * ell, 3e-3, 4e-4, 2.5e-5, 9e-3, maxit=int(__import__("os").environ.get("MAXIT", 1000)), luc=lambda s: (s.A @ s.u)[1::2][top].sum())
print(f'sent,{cach},{n},{ell:g},{int(hong)},{Lp:g},{F:.2f},{F/645.36:.4f},{v:.6f},{s.nn},{k},{int(tran)},{time.time()-t0:.0f}', flush=True)
