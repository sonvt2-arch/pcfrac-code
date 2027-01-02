"""B6 E1 va E3. python3 b6.py  (4 tien trinh; bo qua ca da co)."""
import os, csv, math
os.environ['OMP_NUM_THREADS'] = os.environ['MKL_NUM_THREADS'] = '1'
from multiprocessing import Pool
import numpy as np
from scipy.interpolate import PchipInterpolator
from scipy.optimize import minimize_scalar
os.chdir(os.path.dirname(os.path.abspath(__file__)))
R = '../ket_qua/'; D = (50, 100, 200, 400); CACH = ('dg0', 'nmax')

def mot(j):
    import ketcau
    d, al, cach, ell, n = j          # dam: nhip 2,5D; G_c = 1
    F, FG, dl, t, k, tran, nn = ketcau.chay('tpb', cach, n, d, al * d, 1.25 * d, 37000., .2, 1., ell, plane='stress')
    return j, (F, int(tran), nn)

def sent(j):
    import pf2d
    ten, ell, n, cach = j; h = ell / n
    X = pf2d.truc(0, 1, .5, h, 3 * ell, 6 * ell, hmax=.03); Y = pf2d.truc(.5, 1, .5, h, 0, 3 * ell, hmax=.03)
    s = pf2d.PF(X, Y, .5, 210e3, .3, 2.7, ell, cach)
    top = s.xy[:, 1] > 1 - 1e-9; fix = np.zeros(2 * s.nn, bool); val = np.zeros(2 * s.nn); fix[1::2] = s.lk | top; fix[0::2] = top
    def dat(v): val[1::2][top] = v / 2; return fix, val[fix]
    v, F, k, tran = pf2d.tim_toi_han(s, dat, lambda s: s.mui() > .5 + 3 * ell, 3e-3, 4e-4, 2.5e-5, 9e-3, maxit=1000, luc=lambda s: (s.A @ s.u)[1::2][top].sum())
    return j, (F / 1000, int(tran), s.nn)

def chay(P, f, viec, tep):
    co = {}
    if os.path.exists(R + tep):
        for r in csv.reader(open(R + tep)):
            co[r[0]] = (float(r[1]), int(r[2]), int(r[3]))
    moi = [j for j in viec if repr(j) not in co]
    for j, v in P.imap_unordered(f, moi):
        co[repr(j)] = v; csv.writer(open(R + tep, 'a'), lineterminator='\n').writerow([repr(j), f'{v[0]:.6g}', v[1], v[2]])
    return {j: co[repr(j)] for j in viec}

if __name__ == '__main__':
    do = {}
    for r in csv.DictReader(l for l in open('../../../v14/ket_qua/gregoire_do.csv') if l[0] != '#'):
        do.setdefault((int(r['D_danh_dinh']), float(r['khe'])), []).append(float(r['F_tren_b_N_mm']))
    Fd = {k: np.mean(v) for k, v in do.items()}
    with Pool(4, maxtasksperchild=1) as P:
        J = [('Ani', .015, 2, c) for c in CACH] + [(t, l, n, c) for t, l in (('Yu', .015), ('Zhang', .0075)) for n in (2, 4) for c in CACH] + [('Kristensen', .024, 6, c) for c in CACH]
        E3 = chay(P, sent, J, 'b6_sent.csv'); print('E3 xong', flush=True)
        ells = [2., 3., 4.5, 6.5, 9.]; khop = {}
        for c in CACH:
            l = list(ells)
            for lan in range(3):
                r = chay(P, mot, [(d, .5, c, e, 4) for e in l for d in D], 'b6_dam.csv')
                f = [PchipInterpolator(np.log(l), [math.log(r[d, .5, c, e, 4][0]) for e in l]) for d in D]
                def sse(x):
                    z = np.array([math.log(Fd[d, .5]) - f[i](x) for i, d in enumerate(D)]); return ((z - z.mean())**2).sum()
                xs = np.linspace(math.log(l[0]), math.log(l[-1]), 2001); x = min(xs, key=sse)
                bien = -1 if x == xs[0] else (1 if x == xs[-1] else 0)
                if not bien or lan == 2: break
                l = [round(l[0] / 1.45, 3)] + l if bien < 0 else l + [round(l[-1] * 1.45, 3)]
            ell = round(math.exp(x), 3)
            r = chay(P, mot, [(d, al, c, ell, n) for n in (4, 8) for al in (.5, .2) for d in D], 'b6_dam.csv')
            z = np.array([math.log(Fd[d, .5] / r[d, .5, c, ell, 4][0]) for d in D]); Gc = math.exp(2 * z.mean()); khop[c] = (ell, Gc, bien)
            for al in (.5, .2):
                for d in D:
                    F = r[d, al, c, ell, 4][0] * math.sqrt(Gc); F8 = r[d, al, c, ell, 8][0] * math.sqrt(Gc); v = do[d, al]
                    row = [c, ell, f'{Gc:.5f}', bien, d, al, 'khop' if al == .5 else 'du_bao', f'{Fd[d,al]:.2f}', f'{100*np.std(v,ddof=1)/Fd[d,al]:.1f}', f'{F:.2f}', f'{100*(F/Fd[d,al]-1):.1f}', f'{100*(F8/F-1):.1f}', r[d, al, c, ell, 4][1] or r[d, al, c, ell, 8][1]]
                    csv.writer(open(R + 'b6_E1.csv', 'a'), lineterminator='\n').writerow(row); print(*row, flush=True)
