"""Chien dich Phan B. python3 chay.py nhom... (B1 B3 B4); 4 tien trinh, bo qua ca da co."""
import os, sys, csv, time, subprocess
from multiprocessing import Pool
os.environ['OMP_NUM_THREADS'] = os.environ['MKL_NUM_THREADS'] = '1'
R = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'ket_qua', '')
CA = {'N1': ('cct', 80, 16, 80, 1000, .3, 1, .5, 'strain'), 'N2': ('dent', 60, 36, 60, 1000, .25, 1, .5, 'stress'),
      'N3': ('sent', 1, .7, 1, 1000, .25, 1, .01, 'strain'), 'N4': ('tpb', 100, 30, 300, 1000, .2, 1, 1, 'strain'),
      'N5': ('ct', 80, 32, 48, 1000, .3, 1, .5, 'stress'), 'K6': ('ct', 50, 25, 30, 1000, .38, 1, .25, 'stress'), 'K1': ('cct', 100, 40, 150, 1000, .22, 1, .5, 'strain')}
HEAD = {'ca': 'ten,mo_hinh,cach,n,F_max,F_G,ty_so,x,t,so_nut,so_vong,cham_tran,pdas_loi,giay',
        'kappa': 'cach,n,nu,khe_hong,R,dK,kappa,kappa_can,so_nut,so_vong,cham_tran,giay'}

def mot(j):
    t0 = time.time()
    if j[0] == 'kappa':
        _, cach, n = j
        o = subprocess.run([sys.executable, 'mieng_K.py', cach, str(n), '0.3', '1', '2000'], capture_output=True, text=True, check=True).stdout.strip()
        return 'kappa', o
    import numpy as np, ketcau, pf2d
    _, ten, w, cach, n = j
    if ten == 'SENT':
        ell = .01; h = ell / n; E, nu, Gc = 210e3, .3, 2.7
        X = pf2d.truc(0, 1, .5, h, 3 * ell, 6 * ell, hmax=.03); Y = pf2d.truc(.5, 1, .5, h, 0, 3 * ell, hmax=.03)
        s = pf2d.PF(X, Y, .5, E, nu, Gc, ell, cach, w=w)
        top = s.xy[:, 1] > 1 - 1e-9; fix = np.zeros(2 * s.nn, bool); val = np.zeros(2 * s.nn)
        fix[1::2] = s.lk | top; fix[0::2] = top
        def dat(v): val[1::2][top] = v / 2; return fix, val[fix]
        t, F, k, tran = pf2d.tim_toi_han(s, dat, lambda s: s.mui() > .5 + 3 * ell, 3e-3, 4e-4, 2.5e-5, 9e-3, maxit=1000,
                                         luc=lambda s: (s.A @ s.u)[1::2][top].sum())
        FG, x, nn = 645.36, .0363, s.nn
    else:
        hh, W, a, H, E, nu, Gc, ell, plane = CA[ten]
        cu = pf2d.PF.giai_d; loi = []
        def gd(s): cu(s); loi.append(getattr(s, 'pdas_loi', False))
        pf2d.PF.giai_d = gd
        F, FG, dl, t, k, tran, nn = ketcau.chay(hh, cach, n, W, a, H, E, nu, Gc, ell, plane=plane, w=w)
        pf2d.PF.giai_d = cu; x = dl * ell
    pl = int(any(loi)) if ten != 'SENT' else int(getattr(s, 'pdas_loi', False))
    return 'ca', f'{ten},{w},{cach},{n},{F:.6g},{FG:.6g},{F/FG:.5f},{x:.5f},{t:.6g},{nn},{k},{int(tran)},{pl},{time.time()-t0:.0f}'

def khoa(kind, r): return (kind, r[0], r[1], r[2], int(r[3])) if kind == 'ca' else (kind, r[0], int(r[1]))

def viec(nhom):
    if nhom == 'B1': return [('ca', t, 'AT2', c, n) for n in (2, 4, 8) for t in ('N1', 'N2', 'N3', 'N4', 'N5') for c in ('dg0', 'nmax', 'nmean')]
    if nhom == 'B4': return [('ca', t, 'AT1', c, n) for n in (2, 4, 8) for t in ('SENT', 'N1', 'N4') for c in ('dg0', 'nmax')]
    if nhom == 'K': return [('ca', 'K1', 'AT2', c, 2) for c in ('dg0', 'nmax')]
    if nhom == 'K6': return [('ca', 'K6', 'AT2', c, 2) for c in ('dg0', 'nmax')]
    return [('kappa', c, n) for n in (2, 4, 8, 16) for c in ('quad', 'l2', 'nmean') if not (n == 4 and c != 'nmean')] + [('kappa', c, 32) for c in ('dg0', 'nmax')]

if __name__ == '__main__':
    os.chdir(os.path.dirname(os.path.abspath(__file__)))
    xong = set()
    for kind in HEAD:
        if os.path.exists(R + kind + '.csv'): xong |= {khoa(kind, r) for r in list(csv.reader(open(R + kind + '.csv')))[1:]}
        else: open(R + kind + '.csv', 'w').write(HEAD[kind] + '\n')
    J = [j for g in sys.argv[1:] for j in viec(g) if j not in xong]
    print(len(J), 'viec', flush=True)
    with Pool(4, maxtasksperchild=1) as p:
        for kind, line in p.imap_unordered(mot, J):
            open(R + kind + '.csv', 'a').write(line + '\n'); print(line, flush=True)
