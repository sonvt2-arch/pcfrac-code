"""Rut tai dinh tu du lieu tho Gregoire (Zenodo 24785838, CC BY 4.0). python3 -I doc_gregoire.py THU_MUC > ket_qua/gregoire_do.csv"""
import re, sys, glob, os, statistics as st
R = sys.argv[1]; kt = {}
for l in open(f'{R}/README.md', encoding='utf8'):
    c = [x.strip() for x in l.strip().strip('|').split('|')]
    if len(c) >= 8 and re.fullmatch(r'Ep\d+', c[0]): kt[c[0]] = (int(c[1]), int(c[2]), float(c[4]), float(c[6]), float(c[7]))
print('mau,D_danh_dinh,khe,D,b,a0,F_dinh_kN,F_tren_b_N_mm'); nh = {}
for f in sorted(glob.glob(f'{R}/Figures-B1-B2-B3/*.txt')):
    ep = re.search(r'Ep\d+', f).group(0); n, i, D, b, a0 = kt[ep]
    dl = [l.replace(',', '.').split() for l in open(f, encoding='latin1')]
    hd = [l for l in open(f, encoding='latin1')][0]; col = next(k for k, x in enumerate(re.split(r'\t+|\s{2,}|;', hd.strip('# \n'))) if re.search('force|load', x, re.I))
    v = [float(r[col]) for r in dl if len(r) > col and re.fullmatch(r'[-+\d.eE]+', r[col])]
    Fm = max(v); D0 = {1: 400, 2: 200, 3: 100, 4: 50}[n]; khe = {1: .5, 2: .2, 3: 0}[i]
    print(f'{ep},{D0},{khe},{D},{b},{a0},{Fm:.4f},{Fm*1000/b:.2f}'); nh.setdefault((khe, D0), []).append(Fm * 1000 / b)
for k in sorted(nh): print(f'# nhom khe {k[0]} D {k[1]}: n={len(nh[k])} TB={st.mean(nh[k]):.2f} CV={100*st.stdev(nh[k])/st.mean(nh[k]) if len(nh[k])>1 else 0:.1f}%')
