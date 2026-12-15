Kiem chuan k=1 vs nx800 deu:
  dg0: 716.76 vs 716.74: +0.003 %  -> tin
  cg1nmax: 643.97 vs 644.04: -0.011 %  -> tin
  cg1nmean: 691.34 vs 691.33: +0.001 %  -> tin
Richardson DG0 (k1,k2,k3): p = 0.981, F_inf = 701.36, GCI = 0.70 %
| h dau khe | DG0 | cg1nmax | e_nmax (DG0 cung luoi) | e_nmax (F_inf moi) | cg1nmean | e_nmean (DG0) | e_nmean (F_inf moi) |
|---|---|---|---|---|---|---|---|
| 1/200 | 768.10 | 638.44 | -16.88 | -8.97 | 714.08 | -7.03 | +1.81 |
| 1/400 | 733.41 | 632.49 | -13.76 | -9.82 | 694.34 | -5.33 | -1.00 |
| 1/800 deu | 716.74 | 644.04 | -10.14 | -8.17 | 691.33 | -3.55 | -1.43 |
| 1/800 cb | 716.76 | 643.97 | -10.16 | -8.18 | 691.34 | -3.55 | -1.43 |
| 1/1600 cb | 709.16 | 658.58 | -7.13 | -6.10 | 693.76 | -2.17 | -1.08 |
| 1/3200 cb | 705.31 | 672.66 | -4.63 | -4.09 | 696.87 | -1.20 | -0.64 |
cg1nmax: e = -16.88 / -13.76 / -10.16 / -7.13 / -4.63; Richardson 3 luoi min (1/800,1/1600,1/3200): p = 0.272 (ngoai [0,5; 4]: khong ap dung); log (3 luoi min): e = -36.72 -2.763*log2 h, e=0 tai h* = 1/10001; |e| giam don dieu 5 luoi: True
cg1nmean: e = -7.03 / -5.33 / -3.55 / -2.17 / -1.20; Richardson 3 luoi min (1/800,1/1600,1/3200): p = 0.496 (ngoai [0,5; 4]: khong ap dung); log (3 luoi min): e = -14.81 -1.175*log2 h, e=0 tai h* = 1/6232; |e| giam don dieu 5 luoi: True
