"""TC6: luat luc keo - do mo cua dai 1D (khong tham so). E' = Gc = 1; J_app = int psi d(int_hang (1-g)).
mot hang (bang S24): hai nut cua hang nhan theta*psi. doi xung (S29): hang [0,h], nut giua 1, nut bien theta; nhan doi."""
import numpy as np
from scipy.linalg import solveh_banded
q, w = np.polynomial.legendre.leggauss(3); N = np.stack([(1 - q) / 2, (1 + q) / 2], 1)
def japp(r, cach, dx):                          # r = h/ell, ell = 1
    n = int(30 / r); h = r
    if dx: hang = 0
    else: n = 2 * n + 1; hang = n // 2
    xi = np.concatenate([[0], np.logspace(-6, 9, 3000)]); I = []; P = []
    th = {'nmean': .5, 'nmax': 1.}.get(cach)
    for p in xi:
        Hq = np.zeros((n, 3))
        if cach == 'dg0': Hq[hang] = p
        else:
            H = np.zeros(n + 1); H[hang] = p * (1. if dx else th); H[hang + 1] = p * th
            Hq = H[np.stack([np.arange(n), np.arange(1, n + 1)], 1)] @ N.T
        k = np.einsum('eq,qi,qj,q->eij', 2 * Hq + 1, N, N, w) * h / 2; k += np.array([[1, -1], [-1, 1]]) / h
        f = np.einsum('eq,qi,q->ei', 2 * Hq, N, w) * h / 2
        A = np.zeros((2, n + 1)); b = np.zeros(n + 1)
        A[1, :-1] += k[:, 0, 0]; A[1, 1:] += k[:, 1, 1]; A[0, 1:] = k[:, 0, 1]; b[:-1] += f[:, 0]; b[1:] += f[:, 1]
        d = solveh_banded(A, b); dq = N @ d[hang:hang + 2]; I.append(h / 2 * w @ (1 - (1 - dq)**2)); P.append(p)
    J = np.trapezoid(P, I); return 2 * J if dx else J
if __name__ == '__main__':
    gam = lambda r, m: np.sqrt(1 + r**2 / 12) + m * r / 2
    S24 = {'dg0': {.5: .972, .25: .994, .125: 1.011, .0625: 1.022}, 'nmax': {.5: .738, .25: .764, .125: .821, .0625: .883}, 'nmean': {.5: 1.021, .25: 1.006, .125: 1.011}}
    k29 = {'dg0': {.5: 1.2, .25: 1.1025, .125: 1.0575, .0625: 1.0425}, 'nmax': {.5: 1.09, .25: .9925, .125: .9725, .0625: .985}}
    with open('../ket_qua/tien_nghiem.csv', 'w') as f:
        f.write('bang,cach,h_ell,du_bao,do_duoc,lech_pt\n')
        for dx, T in ((0, S24), (1, k29)):
            for c in T:
                for r, v in T[c].items():
                    J = japp(r, c, dx); J, v = (J, v**2) if dx else (J / (1 + r / 2), v)
                    l = f"{'S29_kappa2' if dx else 'S24'},{c},{r},{J:.4f},{v:.4f},{100*(J/v-1):.1f}"; print(l); f.write(l + '\n')
        for r in (.5, .25, .125): print(r, 'Gamma 1,2,3,4:', [round(gam(r, m), 4) for m in (1, 2, 3, 4)])
