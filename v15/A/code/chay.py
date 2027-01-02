"""Mot ca: python3 chay.py kappa|sent cach nq ell/h [khe_hong]. Ghi them mot dong vao ../ket_qua/<bai>.csv."""
import sys, time, fcntl, numpy as np
from pf2d_a import PFA, truc, tim_toi_han
import mieng_K
bai, cach, nq, n = sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4]); hong = int(sys.argv[5]) if len(sys.argv) > 5 else 0; t0 = time.time()
if bai == 'kappa':
    mieng_K.PF = lambda *a, **k: PFA(*a, nq=nq, **k)
    kq, s, k, tran = mieng_K.mieng(cach, n, .3, hong, 2000.); x = [f'{kq:.4f}', f'{kq**2:.4f}']
else:                                   # nhu v14/code/sent.py
    ell = .01; h = ell / n; X = truc(0, 1, .5, h, 3 * ell, 6 * ell, hmax=.03); Y = truc(.5, 1, .5, h, 0, 3 * ell, hmax=.03)
    s = PFA(X, Y, .5, 210e3, .3, 2.7, ell, cach, khe_hong=bool(hong), nq=nq); top = s.xy[:, 1] > 1 - 1e-9
    fix = np.zeros(2 * s.nn, bool); val = np.zeros(2 * s.nn); fix[1::2] = s.lk | top; fix[0::2] = top
    def dat(v): val[1::2][top] = v / 2; return fix, val[fix]
    v, F, k, tran = tim_toi_han(s, dat, lambda s: s.mui() > .5 + 3 * ell, 3e-3, 4e-4, 2.5e-5, 9e-3, luc=lambda s: (s.A @ s.u)[1::2][top].sum())
    x = [f'{F:.2f}', f'{F/645.36:.4f}']
with open(f'../ket_qua/{bai}.csv', 'a') as f:
    fcntl.flock(f, 2)
    if not f.tell(): f.write('cach,nhat_quan,ell_tren_h,khe_hong,' + ('kappa,kappa2' if bai == 'kappa' else 'F_max,F_tren_FG') + ',so_vong,cham_tran,so_phan_ra,Pg_nho_nhat,khe_doi_ngau,giay\n')
    f.write(','.join(map(str, [cach, nq, n, hong, *x, k, int(tran), s.nfac, f'{s.gmin:.3g}', f'{s.khe_dn:.2g}', int(time.time() - t0)])) + '\n')
