"""Tai Griffith cua SENT tu do men: G = F^2/2 dC/da (nua mo hinh), moi truong hop dan hoi."""
import numpy as np
from pf2d import PF, truc
def C(a, h=.005/4):
    X = truc(0, 1, a, h, .05, .05); Y = truc(0, .5, 0, h, 0, .05)
    s = PF(X, Y, a, 210e3, .3, 2.7, .01, 'dg0'); top = s.xy[:, 1] > .5 - 1e-9
    fix = np.zeros(2*s.nn, bool); fix[1::2] = s.lk | top; fix[0::2] = top; val = np.zeros(2*s.nn); val[1::2][top] = .5
    s.giai_u(fix, val[fix]); F = (s.A @ s.u)[1::2][top].sum()/(1+1e-7); return 1/F
for h in (.00125, .000625):
    da = .01; dC = (C(.5+da, h) - C(.5-da, h)) / 2 / da
    print(h, 'cung buoc 1', 1e-5/C(.5, h), 'F_G', np.sqrt(2*2.7/dC))
