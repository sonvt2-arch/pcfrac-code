"""Doi chieu voi TIEU_CHI.md. python3 phan_tich.py -> in bang, ghi ../ket_qua/doi_chieu_*.csv."""
import csv, math
R = '../ket_qua/'
rd = lambda f: list(csv.DictReader(open(R + f)))
D = {(r['ten'], r['mo_hinh'], r['cach'], int(r['n'])): r for r in rd('ca.csv')}
SE = {('nmax', 2): -16.88, ('nmax', 4): -13.76, ('nmax', 8): -10.14, ('nmean', 2): -7.03, ('nmean', 4): -5.33, ('nmean', 8): -3.55}
KA = {(2, 'dg0'): (1.2675, 3.70), (2, 'nmax'): (1.0925, 6.05), (2, 'nmean'): (1.2075, 5.27),
      (4, 'dg0'): (1.2025, 3.30), (4, 'nmax'): (1.0225, 2.44), (4, 'nmean'): (1.1350, 3.10)}
for c, k, F in (('dg0', 1.1750, 716.74), ('nmax', 1.0425, 644.04), ('nmean', 1.1275, 691.33)):
    KA[8, c] = (k, ((k * 645.36 / F)**2 - 1) / .0363)
F = lambda k: float(D[k]['F_max'])
e = lambda t, w, c, n: 100 * (F((t, w, c, n)) / F((t, w, 'dg0', n)) - 1)
def ghi(ten, head, rows):
    w = csv.writer(open(R + ten, 'w'), lineterminator='\n'); w.writerow(head.split(',')); w.writerows(rows)
    print('\n##', ten, '\n' + head); [print(*r, sep=',') for r in rows]

o = []
for t in ('N1', 'N2', 'N3', 'N4', 'N5', 'K6'):
    for n in (2, 4, 8):
        for c in ('nmax', 'nmean'):
            if (t, 'AT2', c, n) in D and (t, 'AT2', 'dg0', n) in D:
                v = e(t, 'AT2', c, n); o.append([t, n, c, f'{v:.2f}', SE[c, n], f'{v - SE[c, n]:.2f}', int(abs(v - SE[c, n]) <= 3)])
ghi('doi_chieu_B1.csv', 'ca,ell_tren_h,cach,e,e_SENT,lech_diem,dat', o)

o = []
for t in ('N1', 'N2', 'N3', 'N4', 'N5', 'K6'):
    for n in (2, 4, 8):
        law = {}
        for c in ('dg0', 'nmax', 'nmean'):
            if (t, 'AT2', c, n) not in D: continue
            r = D[t, 'AT2', c, n]; x = float(r['x']); k, cs = KA[n, c]; q = k / math.sqrt(1 + cs * x); law[c] = q
            y = float(r['ty_so']); ee = '' if c == 'dg0' else f"{e(t, 'AT2', c, n) - 100 * (q / law['dg0'] - 1):.2f}"
            o.append([t, n, c, f'{x:.4f}', int(x <= .1), f'{cs:.2f}', f'{y:.4f}', f'{q:.4f}', f'{100 * (y / q - 1):.2f}', ee, r['cham_tran']])
ghi('doi_chieu_B2.csv', 'ca,ell_tren_h,cach,x,trong_dk,c,F_so_tren_FG,F_luat_tren_FG,lech_tai_%,lech_e_diem,cham_tran', o)

K = rd('kappa.csv') + [r for r in csv.DictReader(l for l in open('../../../v14/ket_qua/kappa.csv') if l[0] != '#')]
o = {}
for r in K:
    if r['khe_hong'] == '1' and r['nu'] in ('.3', '0.3'):
        n, k = int(r.get('n') or r['ell_tren_h']), float(r['kappa'])
        o[r['cach'], n] = [r['cach'], n, f'{k:.4f}', f'{k * k:.4f}', f'{k * k / (1 + .5 / n):.4f}', r['cham_tran'], f'{k * k / (1 + 1 / n):.4f}']
ghi('doi_chieu_B3.csv', 'cach,ell_tren_h,kappa,kappa2,k2n,cham_tran,k2_tren_1_h_ell_bo_sung_sau_khoa', [o[k] for k in sorted(o)])

o = []
for t in ('SENT', 'N1', 'N4'):
    for n in (2, 4, 8):
        if (t, 'AT1', 'nmax', n) in D and (t, 'AT1', 'dg0', n) in D and ('SENT', 'AT1', 'nmax', n) in D and ('SENT', 'AT1', 'dg0', n) in D:
            v, s = e(t, 'AT1', 'nmax', n), e('SENT', 'AT1', 'nmax', n); r = (D[t, 'AT1', 'nmax', n], D[t, 'AT1', 'dg0', n])
            o.append([t, n, f'{v:.2f}', f'{s:.2f}', f'{v - s:.2f}', F((t, 'AT1', 'dg0', n)), F((t, 'AT1', 'nmax', n)),
                      max(int(q['cham_tran']) for q in r), max(int(q['pdas_loi']) for q in r)])
ghi('doi_chieu_B4.csv', 'ca,ell_tren_h,e,e_SENT_AT1,lech_diem,F_dg0,F_nmax,cham_tran,pdas_loi', o)
