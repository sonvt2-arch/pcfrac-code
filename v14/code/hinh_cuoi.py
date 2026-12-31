"""Ve Hinh 1, 2, 3, 7, 8, 9 cung mot quy cach: kho 135 mm, moi chu 9 pt, Liberation Serif + STIX, nhan o dat ngoai khung.
Chay trong v14/code: PCFRAC_PUB=<pcfrac-code> python3 hinh_cuoi.py"""
import math, os, numpy as np, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib import _mathtext
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle, Polygon
from phan_tich import KA, rd
O = os.environ.get('HINH_RA', '../hinh'); os.makedirs(O, exist_ok=True); PUB = os.environ.get('PCFRAC_PUB', '/home/user/pcfrac-code')
W = 135 / 25.4; _mathtext.SHRINK_FACTOR = .9
plt.rcParams.update({"font.family": "Liberation Serif", "mathtext.fontset": "stix", "font.size": 9, "axes.titlesize": 9, "axes.labelsize": 9, "xtick.labelsize": 9, "ytick.labelsize": 9,
    "legend.fontsize": 9, "axes.linewidth": .6, "xtick.major.width": .6, "ytick.major.width": .6, "xtick.major.size": 2.5, "ytick.major.size": 2.5, "lines.linewidth": 1.1, "pdf.fonttype": 42, "savefig.dpi": 600})
INK = '#1a1a19'
M = {'dg0': ('DG0', INK, 'o', '-'), 'quad': ('Quadrature points', '#7a7a78', 'D', '-'), 'l2': ('$L^2$ projection', '#c98500', 'v', (0, (5, 1.5))), 'nmean': ('Nodal mean', '#1c5cab', '^', (0, (1.2, 1.2))),
     'nmax': ('Nodal maximum', '#c0392b', 's', '-'), 'avg': ('Area-weighted average', '#2e8b57', 'P', (0, (4, 1.2, 1, 1.2))), 'ow': ('Overwrite', '#7b3fa0', 'X', (0, (8, 1.2, 1, 1.2)))}
def luu(f, ten):
    f.canvas.draw(); c = [t.get_fontsize() for t in f.findobj(matplotlib.text.Text) if t.get_text().strip() and t.get_visible()]; assert min(c) == max(c) == 9, (ten, set(c))
    for e in ('pdf', 'png'): f.savefig(f'{O}/{ten}.{e}', bbox_inches='tight', pad_inches=.03, **({'dpi': 200} if e == 'png' else {}))
    plt.close(f)
nhan = lambda a, s: a.set_title(s, loc='left', pad=4)

def h1():
    f, axs = plt.subplots(1, 4, figsize=(W, .32*W)); pos = [(0, 0), (1, 0), (0, 1), (1, 1)]; col = ['#d5e4f7', '#fbe1d8', '#d1efe4', '#fbebcc']
    for j, a in enumerate(axs):
        a.set_xlim(-.08, 2.08); a.set_ylim(-.72, 2.08); a.set_aspect('equal'); a.axis('off'); nhan(a, f'({"abcd"[j]})')
        for k, ((x, y), c) in enumerate(zip(pos, col)):
            a.add_patch(Rectangle((x, y), 1, 1, fc=c, ec='none'))
            if j != 3: a.text(x + (.1 if x == 0 else .9), y + (.1 if y == 0 else .9), str(k+1), ha='left' if x == 0 else 'right', va='bottom' if y == 0 else 'top')
        for z in (0, 1, 2): a.plot([0, 2], [z, z], color=INK, lw=.6); a.plot([z, z], [0, 2], color=INK, lw=.6)
        if j < 2: a.plot(1, 1, 'o', ms=6.5, mfc=INK if j == 0 else 'white', mec=INK, mew=1, zorder=5)
        if j == 2: [a.plot(x+.5, y+.5, 's', ms=5, color=INK, zorder=5) for x, y in pos]
        if j == 3: g = .5/3**.5; [a.plot(x+.5+s*g, y+.5+t*g, 'x', ms=4.5, color=INK, mew=.9) for x, y in pos for s in (-1, 1) for t in (-1, 1)]
        a.text(1, -.12, ['value of the last\nelement, 4', 'maximum or\nmean of 1 to 4', 'one value\nper element', 'four values\nper element'][j], ha='center', va='top')
    f.subplots_adjust(left=.005, right=.995, wspace=.08); luu(f, 'Figure_storage')

def h2():
    f, axs = plt.subplots(1, 2, figsize=(W, .38*W))
    for a, k in zip(axs, 'ab'):
        a.set_xlim(-.3, 1.45); a.set_ylim(-.34, 1.36); a.set_aspect('equal'); a.axis('off'); nhan(a, f'({k})')
        a.add_patch(Rectangle((0, 0), 1, 1, fc='#f2f1ed', ec=INK, lw=.8)); a.plot([0, .5], [.5, .5], color=INK, lw=2, solid_capstyle='butt'); a.text(.25, .55, 'notch', ha='center', va='bottom')
        for x in np.linspace(.06, .94, 7): a.add_patch(Polygon([[x, -.008], [x-.04, -.075], [x+.04, -.075]], fc='white', ec=INK, lw=.6))
        do = dict(arrowstyle='<->', lw=.6, color=INK, shrinkA=0, shrinkB=0, mutation_scale=7)
        a.annotate('', xy=(1.13, 0), xytext=(1.13, 1), arrowprops=do); a.text(1.19, .5, '1 mm', va='center'); a.annotate('', xy=(.5, .33), xytext=(0, .33), arrowprops=do); a.text(.25, .28, '0.5 mm', ha='center', va='top')
        a.text(.5, -.13, '$u_x = u_y = 0$', ha='center', va='top'); t = dict(arrowstyle='-|>', lw=.8, color=INK, shrinkA=0, shrinkB=0, mutation_scale=8)
        if k == 'a': [a.annotate('', xy=(x, 1.18), xytext=(x, 1.01), arrowprops=t) for x in (.2, .5, .8)]; a.text(.5, 1.22, '$u_y$ prescribed, $u_x = 0$', ha='center', va='bottom')
        else: a.annotate('', xy=(.85, 1.09), xytext=(.15, 1.09), arrowprops=t); a.text(.5, 1.16, '$u_x$ prescribed, $u_y = 0$', ha='center', va='bottom')
    f.subplots_adjust(left=.01, right=.99, wspace=.05); luu(f, 'Figure_plate')

def h3():
    f, axs = plt.subplots(1, 3, figsize=(W, .47*W), sharey=True); D = {'dg0': 'dg0', 'nmax': 'cg1nmax', 'nmean': 'cg1nmean', 'l2': 'cg1l2', 'avg': 'cg1avg', 'ow': 'cg1'}
    def tep(c, n):
        if n == 800: d, k = {'cg1': ('2026-11-24-vong11-D', 'KE'), 'cg1l2': ('2026-11-24-vong11-D', 'KL'), 'cg1avg': ('2026-11-24-vong11-D', 'KL')}.get(c, ('2026-11-17-vong11-A', 'KM')); return f'{PUB}/ket-qua/{d}/loaddisp_{k}_{c}_geo_nx800_n4.txt'
        return f"{PUB}/ket-qua/2026-11-17-vong11-A/loaddisp_KB_{c}_geo{'' if n == 200 else '_nx400'}_n1.txt"
    for a, n, l, lo, hi in zip(axs, (200, 400, 800), 'abc', (4.7, 4.7, 4.75), (6.7, 5.85, 5.6)):
        d0 = np.loadtxt(tep('dg0', n)); i0 = abs(d0[:, 1]).argmax(); lech = 0
        for k in ('avg', 'dg0', 'ow', 'l2', 'nmean', 'nmax'):
            t, m, mk, ls = M[k]; z = np.loadtxt(tep(D[k], n)); u, F = 1e3*z[:, 0], abs(z[:, 1]); i = F.argmax()
            if k in ('avg', 'dg0'): a.plot(u[:i+1], F[:i+1], color='#a9a8a4', lw=1.1, zorder=1)
            else: lech = max(lech, abs(F[i]/np.interp(z[i, 0], d0[:i0+1, 0], abs(d0[:i0+1, 1])) - 1))
            a.plot(u[i:], F[i:], color=m, ls=ls, zorder=3); a.plot(u[i], F[i], 'o', ms=3.5, color=m, mec='white', mew=.5, zorder=5, clip_on=False); print(n, k, f'{F[i]:.2f}')
        print('  lech nhanh tang lon nhat', f'{100*lech:.2f}%'); a.set_xlim(lo, hi); a.set_ylim(0, 820); nhan(a, f'({l}) $h/\\ell$ = {200/n/2:g}'); a.set_xticks({200: [5, 6], 400: [5, 5.5], 800: [5, 5.5]}[n])
        for s in ('top', 'right'): a.spines[s].set_visible(False)
    axs[0].set_ylabel('Load (N/mm)'); axs[1].set_xlabel(r'Top-edge displacement ($10^{-3}$ mm)')
    f.legend([Line2D([], [], color=M[k][1], ls=M[k][3]) for k in ('dg0', 'nmax', 'nmean', 'l2', 'avg', 'ow')], [M[k][0] for k in ('dg0', 'nmax', 'nmean', 'l2', 'avg', 'ow')], ncol=3, loc='lower center', frameon=False, columnspacing=1.4)
    f.tight_layout(rect=(0, .16, 1, 1), w_pad=.8); luu(f, 'Figure_loaddisp')

def h7():
    hd = [.5, .25, .125]; hc = [.0625, .03125, .015625]; F = {'dg0': ([768.10, 733.41, 716.74], [709.16, 705.31, 703.75]), 'nmean': ([714.08, 694.34, 691.33], [693.76, 696.87, 699.07]), 'nmax': ([638.44, 632.49, 644.04], [658.58, 672.66, 683.27])}
    f, ax = plt.subplots(1, 2, figsize=(W, .44*W))
    for k, (d, c) in F.items():
        t, m, mk, _ = M[k]
        for a, y in ((ax[0], d+c), (ax[1], [100*(p/q-1) for p, q in zip(d+c, F['dg0'][0]+F['dg0'][1])])):
            if a is ax[1] and k == 'dg0': continue
            a.plot(hd+hc, y, color=m, zorder=2); a.plot(hd, y[:3], mk, color=m, ms=4.5, zorder=3, label=t); a.plot(hc, y[3:], mk, mfc='white', mec=m, mew=1, ms=4.5, zorder=3)
    ax[0].axhline(701.36, color='.45', lw=.8, ls='--', zorder=1); ax[1].axhline(0, color='.45', lw=.6, zorder=1); ax[0].set_ylabel(r'Peak load $F_\mathrm{max}$ (N/mm)'); ax[1].set_ylabel('Peak-load deviation $e$ (%)'); ax[0].set_ylim(615, 785); ax[1].set_ylim(-19, 1)
    for a, l in zip(ax, 'ab'):
        a.set_xscale('log', base=2); a.set_xticks(hd+hc); a.set_xticklabels(['1/2', '1/4', '1/8', '1/16', '1/32', '1/64']); a.minorticks_off(); a.set_xlabel(r'$h/\ell$ at the notch tip'); nhan(a, f'({l})')
        for s in ('top', 'right'): a.spines[s].set_visible(False)
    f.legend(*ax[0].get_legend_handles_labels(), ncol=3, loc='lower center', frameon=False, handletextpad=.3); f.tight_layout(rect=(0, .08, 1, 1), w_pad=1.5); luu(f, 'Figure_convergence')

def h8():
    f, ax = plt.subplots(1, 3, figsize=(W, .48*W), gridspec_kw=dict(width_ratios=[1.3, 1, 1])); k = [r for r in rd('kappa.csv') if r['nu'] == '.3' and r['R'] == '2000']
    for c in ('dg0', 'quad', 'l2', 'nmean', 'nmax'):
        t, m, d, _ = M[c]
        for kh in ('0', '1'):
            z = sorted((1/float(r['ell_tren_h']), float(r['kappa'])**2) for r in k if r['cach'] == c and r['khe_hong'] == kh)
            if len(z) > 1: ax[0].plot(*zip(*z), color=m, marker=d, ms=4, mfc=m if kh == '0' else 'white', ls='-' if kh == '0' else (0, (3, 1.5)), label=t if kh == '0' else None)
    ax[0].set_xscale('log', base=2); ax[0].set_xticks([.0625, .125, .25, .5]); ax[0].set_xticklabels(['1/16', '1/8', '1/4', '1/2']); ax[0].minorticks_off(); ax[0].axhline(1, color='.45', lw=.8, ls=':', zorder=1); ax[0].set_xlabel(r'$h/\ell$'); ax[0].set_ylabel(r'Apparent toughness $\kappa^2$'); nhan(ax[0], '(a)')
    for a, n, l in ((ax[1], '2', '(b)'), (ax[2], '4', '(c)')):
        x = np.linspace(0, .1, 50)
        for c in ('dg0', 'nmean', 'nmax'):
            t, m, d, _ = M[c]; kp, cc = KA[n, c]; a.plot(x, kp/np.sqrt(1+cc*x), color=m, zorder=2)
            q = [(float(r['ell_dlnG_da']), float(r['ty_so'])) for r in rd('tap_kiem.csv') if r['ell_tren_h'] == n and r['cach'] == c]; a.plot(*zip(*[z for z in q if z[0] <= .1]), d, color=m, ms=4.5, mfc='white', mew=1, zorder=3)
        a.set_xlim(0, .1); a.set_ylim(.85, 1.3); a.set_xticks([0, .05, .1]); a.set_xticklabels(['0', '0.05', '0.1']); a.set_xlabel(r'$\ell\,\mathrm{d}\ln G/\mathrm{d}a$'); nhan(a, f'{l} $h/\\ell$ = 1/{n}')
    ax[1].set_ylabel(r'$F_\mathrm{max}/F_\mathrm{G}$'); ax[2].set_yticklabels([])
    for a in ax: [a.spines[s].set_visible(False) for s in ('top', 'right')]
    f.legend(*ax[0].get_legend_handles_labels(), ncol=3, loc='lower center', frameon=False, columnspacing=1.4); f.tight_layout(rect=(0, .16, 1, 1), w_pad=.8); luu(f, 'Figure_transfer')

def h9():
    g = {}; [g.setdefault((r['khe'], r['D_danh_dinh']), []).append(float(r['F_tren_b_N_mm'])) for r in rd('gregoire_do.csv')]; C = rd('doi_chieu_C.csv'); mu = {(r['cach'], r['ten']): float(r['F_max']) for r in rd('gregoire_du_bao_mu.csv')}
    f, ax = plt.subplots(1, 2, figsize=(W, .47*W), sharey=True); Ds = ['50', '100', '200', '400']
    for a, al, l in zip(ax, ('0.5', '0.2'), 'ab'):
        a.axhline(1, color='.45', lw=.6, zorder=1)
        for i, D in enumerate(Ds):
            v = g[al, D]; tb = np.mean(v); a.add_patch(Rectangle((i-.32, min(v)/tb), .64, (max(v)-min(v))/tb, fc='#d9d8d3', ec='none', zorder=0))
            for c, dx in (('dg0', -.14), ('nmax', .14)):
                _, m, mk, _ = M[c]; a.plot(i+dx, mu[c, f'G{D}_{al}_n4']/tb, mk, color=m, ms=5); a.plot(i+dx, next(float(r['F_so_N_mm']) for r in C if (r['cach'], r['D'], r['khe']) == (c, D, al))/tb, mk, mfc='white', mec=m, mew=1, ms=5)
        a.set_xticks(range(4)); a.set_xticklabels(Ds); a.set_xlim(-.5, 3.5); a.set_ylim(0, 4); a.set_xlabel(r'Beam depth $D_\mathrm{b}$ (mm)'); nhan(a, f'({l}) notch {al}$D_\\mathrm{{b}}$')
        for s in ('top', 'right'): a.spines[s].set_visible(False)
    ax[0].set_ylabel('Computed / measured load'); L = lambda c, r: Line2D([], [], ls='', marker=M[c][2], mfc=M[c][1] if r else 'white', mec=M[c][1], ms=5)
    f.legend([L('dg0', 1), L('dg0', 0), L('nmax', 1), L('nmax', 0), Rectangle((0, 0), 1, 1, fc='#d9d8d3')], ['DG0, blind', 'DG0, calibrated', 'Nodal maximum, blind', 'Nodal maximum, calibrated', 'Range of tests'], ncol=3, loc='lower center', frameon=False, columnspacing=1.4, handletextpad=.4)
    f.tight_layout(rect=(0, .16, 1, 1), w_pad=1); luu(f, 'Figure_beams')
if __name__ == '__main__':
    for h in (h1, h2, h3, h7, h8, h9): h()
