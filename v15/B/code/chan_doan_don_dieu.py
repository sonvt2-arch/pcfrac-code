"""Chan doan (ngoai tieu chi): tang K don dieu buoc 0,005 tu 0,90 (khong chia doi). Ghi (K/K_G, vi tri mui).
python3 chan_doan_don_dieu.py cach n"""
import os, sys
os.environ['OMP_NUM_THREADS'] = os.environ['MKL_NUM_THREADS'] = '1'
import numpy as np, pf2d, mieng_K
c, n = sys.argv[1], int(sys.argv[2])
def ramp(s, datbien, dung, *a, **k):
    for t in np.arange(.9, 1.2, .005):
        s.buoc(*datbien(t), tol=1e-5, maxit=5000, dung=dung)
        open(f'../ket_qua/don_dieu_{c}_{n}.csv', 'a').write(f'{t:.3f},{s.mui():.4f}\n')
        if dung(s): break
    return t - .005, 0, 0, False
mieng_K.tim_toi_han = ramp
open(f'../ket_qua/don_dieu_{c}_{n}.csv', 'w').write('K_tren_KG,mui_tren_ell\n')
mieng_K.mieng(c, n, .3, 1, 2000.)
