"""Cham TC3, TC4, TC5 tu ket_qua/kappa.csv, sent.csv (bo sung so cu v14). In bang va ghi ket_qua/cham.csv."""
import csv, math
K, F, T = {}, {}, {}
for r in csv.DictReader(open('../../../v14/ket_qua/kappa.csv')):
    if r['R'] == '2000' and float(r['nu']) == .3: K[r['cach'], 0, int(r['ell_tren_h']), int(r['khe_hong'])] = float(r['kappa'])**2
for r in csv.DictReader(open('../../../v14/ket_qua/sent.csv')):
    if r['ell'] == '0.01' and r['vung_min'] == '6': F[r['cach'], 0, int(r['ell_tren_h'])] = float(r['F_max'])
for ten, D in (('kappa', K), ('sent', F)):
    for r in csv.DictReader(open(f'../ket_qua/{ten}.csv')):
        k = (r['cach'], int(r['nhat_quan']), int(r['ell_tren_h'])); T[(ten, *k, r['khe_hong'])] = (r['so_vong'], r['so_phan_ra'], r['giay'], r['cham_tran'])
        D[k + ((int(r['khe_hong']),) if ten == 'kappa' else ())] = float(r['kappa'])**2 if ten == 'kappa' else float(r['F_max'])
G = lambda n, m: math.sqrt(1 + 1 / n**2 / 12) + m / 2 / n
out = [['cach', 'nhat_quan', 'dai_luong', 'h_ell_1_2', 'h_ell_1_4', 'h_ell_1_8', 'so_quad_pt_2', 'so_quad_pt_4', 'so_quad_pt_8', 'so_Gamma_pt_2', 'so_Gamma_pt_4', 'so_Gamma_pt_8']]
f = lambda x, p: '-' if x is None else f'{x:{p}}'
for c, q in [('dg0', 0), ('quad', 0)] + [(c, q) for c in ('nmean', 'nmax', 'lump', 'l2') for q in (0, 1)] + [('l2', 2)]:
    for ten in ('kappa2_d1', 'kappa2_tudo', 'F_sent'):
        g = (lambda c, q, n: F.get((c, q, n))) if ten == 'F_sent' else (lambda c, q, n, h=int(ten == 'kappa2_d1'): K.get((c, q, n, h)))
        v = [g(c, q, n) for n in (2, 4, 8)]; r = [g('quad', 0, n) for n in (2, 4, 8)]; m = 4 if q == 1 and c in ('nmean', 'nmax', 'lump') else 2
        if any(v): out.append([c, q, ten, *[f(x, '.2f' if ten == 'F_sent' else '.3f') for x in v], *[f(100 * (x / y - 1) if x and y else None, '+.1f') for x, y in zip(v, r)],
            *[f(100 * (x / G(n, m) - 1) if x and ten == 'kappa2_d1' and (q or c in ('dg0', 'quad')) else None, '+.1f') for x, n in zip(v, (2, 4, 8))]])
csv.writer(open('../ket_qua/cham.csv', 'w')).writerows(out)
for o in out: print(*o, sep=' | ')
print('cham tran:', [k for k, v in T.items() if v[3] != '0'])
for c in ('nmean', 'nmax', 'lump', 'l2'):
    for n in (2, 4, 8):
        a, b = T.get(('kappa', c, 0, n, '1')), T.get(('kappa', c, 1, n, '1'))
        if a and b: print('chi phi d=1', c, n, 'vong', a[0], b[0], 'giay', a[2], b[2])
