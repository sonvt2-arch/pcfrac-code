"""Bai toan nho quanh mui khe (mieng K): truong K mode I tren bien, tra kappa = K_toi_han / sqrt(E' Gc).
Tuyen tinh theo ti le (AT2): kappa chi phu thuoc cach luu, h/ell, nu, kieu khe. E = Gc = ell = 1.
python3 mieng_K.py cach n(=ell/h) nu khe_hong(0/1) [R/ell] [dK]"""
import sys, time, numpy as np
from pf2d import PF, truc, tim_toi_han

def mieng(cach, n, nu, hong, R=50., dK=.0025, tol=1e-5):
    h = 1 / n; X = truc(-R, R, 0, h, 3, 6); Y = truc(0, R, 0, h, 0, 3)
    s = PF(X, Y, 0., 1., nu, 1., 1., cach, khe_hong=bool(hong))
    x, y = s.xy.T; bien = (y > R * (1 - 1e-9)) | (abs(x) > R * (1 - 1e-9))
    fix = np.zeros(2 * s.nn, bool); fix[0::2] = bien; fix[1::2] = bien | s.lk
    r = np.hypot(x, y); t = np.arctan2(y, x); kp = 3 - 4 * nu
    c = np.sqrt(s.Ep) / 2 / s.mu * np.sqrt(r / 2 / np.pi) * (kp - np.cos(t))
    U = np.zeros(2 * s.nn); U[0::2] = c * np.cos(t / 2); U[1::2] = c * np.sin(t / 2); U[1::2][s.lk] = 0
    kc, _, vong, tran = tim_toi_han(s, lambda K: (fix, K * U[fix]), lambda s: s.mui() > 3, .8, .08, dK, 2., tol)
    return kc, s, vong, tran

if __name__ == '__main__':
    a = sys.argv; t = time.time(); R = float(a[5]) if len(a) > 5 else 50.; dK = float(a[6]) if len(a) > 6 else .0025
    kap, s, k, tran = mieng(a[1], int(a[2]), float(a[3]), int(a[4]), R, dK)
    print(f'{a[1]},{a[2]},{a[3]},{a[4]},{R:g},{dK:g},{kap:.4f},{kap/np.sqrt(1+.5/int(a[2])):.4f},{s.nn},{k},{int(tran)},{time.time()-t:.0f}', flush=True)
