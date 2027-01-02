"""Ket cau mode I bat ky co mat khe la truc doi xung. Nua mo hinh, khe y = 0, x tu 0 toi a (rong W, nua cao H).
Hinh hoc: sent (ngam, keo), cct (nut giua, x = 0 la truc doi xung), dent (ung suat deu, x = W la truc doi xung),
tpb (dam uon ba diem, nhip 2H), ct (keo lech tam o canh x = 0).
Tra F (luc tren mot don vi day cua nua/toan mau theo ham luc) va tai Griffith tu do mem G = F^2/2 dC/da."""
import sys, time, numpy as np
from pf2d import PF, truc, tim_toi_han

def dung_mo_hinh(hh, W, a, H, h, L, E, nu, Gc, ell, cach, plane, hong=False, w='AT2'):
    """L: nua be rong vung min (don vi dai)."""
    hm = min(W, H) / 25
    X = truc(0, W, a, h, L, 2 * L, hmax=hm); Y = truc(0, H, 0, h, 0, L, hmax=hm)
    # vung khong cho hong: quanh diem dat luc va goi (ung suat cuc bo do luc tap trung)
    if hh == 'tpb': mask = lambda c: ~((np.hypot(c[:, 0] - W, c[:, 1]) < .15 * W) | (np.hypot(c[:, 0], c[:, 1] - H) < .15 * W))
    elif hh == 'ct': mask = lambda c: ~(np.hypot(c[:, 0] - .2 * W, c[:, 1] - .3 * W) < .15 * W)
    else: mask = lambda c: c[:, 1] < .8 * H
    if hh == 'ct':      # duong luoi di qua dung diem dat luc; neu khong do mem nhay theo nut gan nhat khi a doi
        X[np.argmin(abs(X - .2 * W))] = .2 * W; Y[np.argmin(abs(Y - .3 * W))] = .3 * W
    s = PF(X, Y, a, E, nu, Gc, ell, cach, plane=plane, khe_hong=hong, mask=mask, w=w)
    x, y = s.xy.T; e = 1e-9 * W; f = np.zeros(2 * s.nn, bool); v = np.zeros(2 * s.nn); g = np.zeros(2 * s.nn)
    f[1::2] = s.lk
    if hh == 'sent': t = y > H - e; f[0::2] |= t; f[1::2] |= t; v[1::2][t] = .5; g[1::2][t] = 1
    if hh in ('cct', 'dent'):
        t = y > H - e; f[1::2] |= t; v[1::2][t] = .5; g[1::2][t] = 1; f[0::2] |= (x < e) if hh == 'cct' else (x > W - e)
    if hh == 'tpb':
        t = (x > W - e) & (y < 1.01 * h); f[0::2] |= t; v[0::2][t] = -1.; g[0::2][t] = -1   # chuyen vi don vi tai diem dat luc
        i = np.argmin(np.hypot(x, y - H)); f[2 * i] = True
    if hh == 'ct':
        i = np.argmin(np.hypot(x - .2 * W, y - .3 * W)); f[2 * i + 1] = True; v[2 * i + 1] = .5; g[2 * i + 1] = 1
        j = np.argmin(np.hypot(x - W, y)); f[2 * j] = True
    s.hs = 2. if hh == 'tpb' else 1.                    # luc toan phan = hs * phan luc nua mo hinh
    luc = lambda s: s.hs * (g @ (s.A @ s.u))
    return s, f, v, luc

def griffith(hh, W, a, H, E, nu, Gc, plane):
    """F_G va dlnG/da (o luc khong doi) bang sai phan trung tam cua do mem."""
    da = a / 40; h = da / 8
    def C(a):
        s, f, v, luc = dung_mo_hinh(hh, W, a, H, h, 6 * h, E, nu, Gc, 1., 'dg0', plane); s.giai_u(f, v[f]); return (1 + s.kr) / luc(s)
    c = [C(a + k * da) for k in (-2, -1, 1, 2)]
    dC = (c[0] - 8 * c[1] + 8 * c[2] - c[3]) / 12 / da
    dC2 = ((c[3] - c[2]) - (c[1] - c[0])) / da / (3 * da)
    assert dC > 0, f'do mem khong tang theo a: dC/da={dC}'
    ncr = 2 if hh in ('cct', 'dent') else 1            # nua mo hinh chua mot mui; C la cua nua be rong
    return np.sqrt(2 * Gc / dC), dC2 / dC

def chay(hh, cach, n, W, a, H, E, nu, Gc, ell, plane='strain', hong=False, tol=1e-5, maxit=1000, w='AT2'):
    FG, dl = griffith(hh, W, a, H, E, nu, Gc, plane)
    s, f, v, luc = dung_mo_hinh(hh, W, a, H, ell / n, 3 * ell, E, nu, Gc, ell, cach, plane, hong, w)
    s.giai_u(f, v[f]); uG = FG / luc(s) * (1 + s.kr); s.u[:] = 0; s.fac = None
    t, F, k, tran = tim_toi_han(s, lambda t: (f, t * uG * v[f]), lambda s: s.mui() > a + min(3 * ell, .4 * (W - a)), .5, .08, .005, 2.5, tol, maxit, luc)
    return F, FG, dl, t, k, tran, s.nn

if __name__ == '__main__':
    k = dict(z.split('=') for z in sys.argv[1:]); t0 = time.time()
    p = {q: float(k[q]) for q in 'W a H E nu Gc ell'.split()}
    F, FG, dl, t, it, tran, nn = chay(k['hh'], k['cach'], float(k['n']), **p, plane=k.get('plane', 'strain'), hong=k.get('hong') == '1')
    print(','.join(map(str, [k.get('ten', '-'), k['hh'], k['cach'], k['n'], *[f'{p[q]:g}' for q in p], k.get('plane', 'strain'), int(k.get('hong') == '1'),
          f'{F:.6g}', f'{FG:.6g}', f'{F/FG:.4f}', f'{dl*ell if 0 else dl*p["ell"]:.6f}', f'{t:.4f}', nn, it, int(tran), int(time.time() - t0)])), flush=True)
