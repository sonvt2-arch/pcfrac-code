"""Chan doan (ngoai tieu chi): kappa d = 1 o h/ell = 1/16, 1/32 voi dung sai so le 1e-7. python3 chan_doan_tol.py cach n"""
import os, sys, time
os.environ['OMP_NUM_THREADS'] = os.environ['MKL_NUM_THREADS'] = '1'
import mieng_K
c, n, t = sys.argv[1], int(sys.argv[2]), time.time()
k, s, v, tr = mieng_K.mieng(c, n, .3, 1, 2000., tol=1e-7)
open('../ket_qua/chan_doan_tol.csv', 'a').write(f'{c},{n},1e-7,{k:.4f},{k*k/(1+.5/n):.4f},{v},{int(tr)},{time.time()-t:.0f}\n')
