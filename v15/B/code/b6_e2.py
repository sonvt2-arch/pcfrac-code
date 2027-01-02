"""B6 E2: khop (G_c, ell) tren a/D = 0,3 roi ghi du bao (KHONG so voi so do o day). python3 b6_e2.py"""
import os, csv, math
os.environ['OMP_NUM_THREADS'] = os.environ['MKL_NUM_THREADS'] = '1'
from multiprocessing import Pool
import numpy as np
from scipy.interpolate import PchipInterpolator
from b6 import chay, R

def mot(j):
    import ketcau
    d, al, cach, ell, n = j
    F, FG, dl, t, k, tran, nn = ketcau.chay('tpb', cach, n, d, al * d, 1.088 * d, 41240., .172, 1., ell, plane='stress')
    return j, (F, int(tran), nn)

if __name__ == '__main__':
    os.chdir(os.path.dirname(os.path.abspath(__file__)))
    so = {(int(r['D']), float(r['alpha'])): float(r['r_N']) * int(r['D']) / 3.264 for r in csv.DictReader(l for l in open(R + 'b6_hoover_so.csv') if l[0] != '#')}
    D = (40, 93, 215, 500); khop = {k: v for k, v in so.items() if k[1] == .3}   # chi phan khop duoc dung de tim nghiem
    du_bao = [k for k in so if k[1] != .3]
    w = csv.writer(open(R + 'b6_E2_du_bao.csv', 'w'), lineterminator='\n'); w.writerow('cach,ell_mm,Gc_N_mm,o_bien,D,alpha,vai_tro,F_so,doi_h8_%,cham_tran'.split(','))
    with Pool(4, maxtasksperchild=1) as P:
        for c in ('dg0', 'nmax'):
            l = [1.2, 2.4, 4.8, 9.6]
            for lan in range(3):
                r = chay(P, mot, [(d, .3, c, e, 4) for e in l for d in D], 'b6_dam_e2.csv')
                f = [PchipInterpolator(np.log(l), [math.log(r[d, .3, c, e, 4][0]) for e in l]) for d in D]
                def sse(x):
                    z = np.array([math.log(khop[d, .3]) - f[i](x) for i, d in enumerate(D)]); return ((z - z.mean())**2).sum()
                xs = np.linspace(math.log(l[0]), math.log(l[-1]), 2001); x = min(xs, key=sse)
                bien = -1 if x == xs[0] else (1 if x == xs[-1] else 0)
                if not bien or lan == 2: break
                l = [round(l[0] / 1.45, 3)] + l if bien < 0 else l + [round(l[-1] * 1.45, 3)]
            ell = round(math.exp(x), 3)
            keys = [(d, .3) for d in D] + du_bao
            r = chay(P, mot, [(d, al, c, ell, n) for n in (4, 8) for d, al in keys], 'b6_dam_e2.csv')
            z = np.array([math.log(khop[d, .3] / r[d, .3, c, ell, 4][0]) for d in D]); Gc = math.exp(2 * z.mean())
            for d, al in keys:
                F = r[d, al, c, ell, 4]; F8 = r[d, al, c, ell, 8]
                row = [c, ell, f'{Gc:.5f}', bien, d, al, 'khop' if al == .3 else 'du_bao', f'{F[0]*math.sqrt(Gc):.3f}', f'{100*(F8[0]/F[0]-1):.1f}', F[1] or F8[1]]
                w.writerow(row); print(*row, flush=True)
