"""B5: duong R, nang luong mat cat va be rong dai d = 1. python3 b5.py cach n [he_so_vung_min]"""
import os, sys, time
os.environ['OMP_NUM_THREADS'] = os.environ['MKL_NUM_THREADS'] = '1'
import numpy as np, pf2d, mieng_K
os.chdir(os.path.dirname(os.path.abspath(__file__)))
c, n = sys.argv[1], int(sys.argv[2]); m = int(sys.argv[3]) if len(sys.argv) > 3 else 1
DA = (.5, 1, 2, 3, 5); K = {}; t0 = time.time()
cu_truc = mieng_K.truc; mieng_K.truc = lambda a, b, tip, h, Lt, Lp, *x: cu_truc(a, b, tip, h, m * Lt, m * Lp, *x)
cu_u = pf2d.PF.giai_u
def giai_u(s, fix, val):          # giai phong phan ra cu (PARDISO khong tu tra bo nho)
    cu, k = s.fac, s.nfac; cu_u(s, fix, val)
    if cu is not None and s.nfac > k: cu.free_memory(everything=True)
pf2d.PF.giai_u = giai_u

def ramp(s, datbien, dung, *a, **k):
    for t in np.arange(.9, 1.3, .005):
        s.buoc(*datbien(t), tol=1e-5, maxit=5000, dung=lambda s: s.mui() > 5)
        for d in DA:
            if d not in K and s.mui() >= d - 1e-9: K[d] = t
        open(f'../ket_qua/b5_R_{c}_{n}_{m}.csv', 'a').write(f'{t:.3f},{s.mui():.4f}\n')
        if s.mui() > 5 - 1e-9: break
    return t, 0, 0, False
mieng_K.tim_toi_han = ramp

def do(s, x):
    x_, y_ = s.xy.T; cot = np.isclose(x_, x); d = s.d[cot][np.argsort(y_[cot])]; y = np.sort(y_[cot])
    duoi = np.flatnonzero(d <= .99); j = duoi[0] if len(duoi) else len(d)
    b = 0. if j == 0 else y[j - 1] + (d[j - 1] - .99) / (d[j - 1] - d[j]) * (y[j] - y[j - 1])
    E = s.el; xc = s.xy[E].mean(1)[:, 0]; W = 0.
    for ben in (-1, 1):      # trung binh cot phan tu trai va phai nut x
        e = np.flatnonzero(np.isclose(xc, x + ben / n / 2)); de = s.d[E[e]]
        M = np.einsum('qij,e->eij', s.NNd, s.area[e] / 4)
        W += (np.einsum('ei,eij,ej->', de, M, de) / 2 + np.einsum('ei,eij,ej->', de, s.lapl[e], de) / 2) * n
    return W, 2 * b      # W da cong hai cot = 2 x trung binh = nang luong ca hai phia

open(f'../ket_qua/b5_R_{c}_{n}_{m}.csv', 'w').write('K_tren_KG,mui_tren_ell\n')
_, s, *_ = mieng_K.mieng(c, n, .3, 1, 2000.)
g, w = np.mean([do(s, 1.), do(s, 2.)], axis=0)
k2 = [K.get(d, np.nan)**2 for d in DA]
open('../ket_qua/b5.csv', 'a').write(f'{c},{n},{m},{g:.4f},{w:.4f},{w*n:.2f},' + ','.join(f'{v:.4f}' for v in k2) + f',{s.mui():.3f},{s.nn},{time.time()-t0:.0f}\n')
