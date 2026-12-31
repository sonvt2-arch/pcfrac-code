"""Fig. 8 (do dai bieu kien; luat chuyen giao) va Fig. 9 (dam be tong). python3 hinh_v14.py"""
import csv, os, numpy as np, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
from phan_tich import KA, rd
O = '../hinh'; os.makedirs(O, exist_ok=True)
plt.rcParams.update({"font.family": "Liberation Serif", "mathtext.fontset": "stix", "font.size": 9, "axes.linewidth": .6, "legend.fontsize": 8.5, "pdf.fonttype": 42})
M = {'dg0': ('DG0', '#1a1a19', 'o'), 'quad': ('Quadrature points', '#7a7a78', 'D'), 'l2': ('$L^2$ projection', '#c98500', 'v'), 'nmean': ('Nodal mean', '#1c5cab', '^'), 'nmax': ('Nodal maximum', '#c0392b', 's')}
k = [r for r in rd('kappa.csv') if r['nu'] == '.3' and r['khe_hong'] == '0' and r['R'] == '2000']
fig, ax = plt.subplots(1, 3, figsize=(135/25.4, 62/25.4), gridspec_kw=dict(width_ratios=[1, 1, 1]))
for c, (t, m, d) in M.items():
    z = sorted((1/float(r['ell_tren_h']), float(r['kappa'])**2) for r in k if r['cach'] == c); ax[0].plot(*zip(*z), color=m, marker=d, ms=4, lw=1, label=t, zorder=3 if c == 'l2' else 2)
kh = [r for r in rd('kappa.csv') if r['nu'] == '.3' and r['khe_hong'] == '1' and r['R'] == '2000']
for c in ('dg0', 'nmax'):
    t, m, d = M[c]; z = sorted((1/float(r['ell_tren_h']), float(r['kappa'])**2) for r in kh if r['cach'] == c); ax[0].plot(*zip(*z), color=m, marker=d, ms=4, lw=1, ls='--', mfc='white')
ax[0].set_xscale('log', base=2); ax[0].set_xticks([.0625, .125, .25, .5]); ax[0].set_xticklabels(['1/16', '1/8', '1/4', '1/2']); ax[0].minorticks_off()
ax[0].axhline(1, color='k', lw=.6, ls=':'); ax[0].set_xlabel(r'$h/\ell$'); ax[0].set_ylabel(r'Apparent toughness $\kappa^2$'); ax[0].set_title('(a)', loc='left', fontsize=9)
for a, n, l in ((ax[1], '2', '(b)'), (ax[2], '4', '(c)')):
    x = np.linspace(0, .1, 50)
    for c in ('dg0', 'nmean', 'nmax'):
        t, m, d = M[c]; kp, cc = KA[n, c]; a.plot(x, kp/np.sqrt(1+cc*x), color=m, lw=1)
        q = [(float(r['ell_dlnG_da']), float(r['ty_so'])) for r in rd('tap_kiem.csv') if r['ell_tren_h'] == n and r['cach'] == c]; a.plot(*zip(*[z for z in q if z[0] <= .1]), d, color=m, ms=4.5, mfc='white', mew=1)
    a.set_xlim(0, .1); a.set_ylim(.85, 1.3); a.set_xlabel(r'$\ell\,\mathrm{d}\ln G/\mathrm{d}a$'); a.set_title(f'{l} $h/\\ell$ = 1/{n}', loc='left', fontsize=9)
ax[1].set_ylabel(r'$F_{\max}/F_\mathrm{G}$'); ax[2].set_yticklabels([])
h, t = ax[0].get_legend_handles_labels(); fig.legend(h, t, ncol=5, loc='lower center', frameon=False, columnspacing=.8, handletextpad=.3, handlelength=1.6)
fig.tight_layout(rect=(0, .09, 1, 1), w_pad=.6); fig.savefig(O+'/Figure_transfer.pdf'); fig.savefig(O+'/Figure_transfer.png', dpi=200)
try: C = rd('doi_chieu_C.csv')
except FileNotFoundError: raise SystemExit('chua co phan C')
g = [r for r in rd('gregoire_do.csv') if r['khe'] != '0']; mu = rd('gregoire_du_bao_mu.csv')
fig, ax = plt.subplots(1, 2, figsize=(135/25.4, 64/25.4), sharey=True)
for a, al, l in ((ax[0], '0.5', r'(a) notch 0.5$D_\mathrm{b}$'), (ax[1], '0.2', r'(b) notch 0.2$D_\mathrm{b}$')):
    a.plot([float(r['D_danh_dinh']) for r in g if r['khe'] == al], [float(r['F_tren_b_N_mm']) for r in g if r['khe'] == al], 'x', color='k', ms=5, label='Measured', zorder=4)
    for c, dx in (('dg0', 1), ('nmax', 1)):
        t, m, d = M[c]; z = sorted((float(r['D']), float(r['F_so_N_mm'])) for r in C if r['cach'] == c and r['khe'] == al); a.plot(*zip(*z), color=m, marker=d, ms=5, mfc='none', lw=1, ls='-' if c == 'dg0' else '--', label=t+', calibrated')
        z = sorted((float(r['W']), float(r['F_max'])) for r in mu if r['cach'] == c and r['ten'].endswith(f'_{al}_n4')); a.plot(*zip(*z), color=m, lw=1, ls=':', marker=d, ms=3, label=t+', blind')
    a.set_xscale('log'); a.set_yscale('log'); a.set_xticks([50, 100, 200, 400]); a.set_xticklabels(['50', '100', '200', '400']); a.minorticks_off(); a.set_xlabel(r'Beam depth $D_\mathrm{b}$ (mm)'); a.set_title(l, loc='left', fontsize=9)
    a.set_yticks([20, 50, 100, 200, 500]); a.set_yticklabels(['20', '50', '100', '200', '500'])
ax[0].set_ylabel('Peak load per width (N/mm)'); h, t = ax[0].get_legend_handles_labels()
fig.legend(h, t, ncol=3, loc='lower center', frameon=False, columnspacing=1, handletextpad=.4); fig.tight_layout(rect=(0, .15, 1, 1)); fig.savefig(O+'/Figure_beams.pdf'); fig.savefig(O+'/Figure_beams.png', dpi=200)
