"""Figures for classes/manuscript/manuscript.tex (EPL, OUP template: text width 6.76 in, column 3.26 in).
Run from classes/manuscript_epl."""
import sys, json, numpy as np
sys.path[:0] = ['..', '../../beyond', '../../rg']
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection
import qdiv, divisions
from diffraction import RULES
plt.rcParams.update({'font.size': 8, 'axes.linewidth': 0.6, 'lines.linewidth': 1.0,
                     'xtick.major.width': 0.6, 'ytick.major.width': 0.6, 'legend.frameon': False})
R = '../results/'
COL = {'golden-avoid': '#d35400', '(5,1)': '#16a085', '(5,1)-avoid': '#48c9b0', '(3,2)-avoid': '#bb8fce', 'uniform': '#7f8c8d', 'plastic51-avoid': '#48c9b0', 'regular': 'k', 'golden': '#c0392b', 'supergolden': '#e67e22', 'theta4': '#d4a017', 'plastic': '#8e44ad',
       'r0.3': '#2980b9', 'golden-side': '#27ae60', 'largest-uniform': '#7f8c8d', 'balanced': '#16a085', 'SR': '#34495e'}
LAB = {'golden-avoid': r'$r=\tau^{-2}$, anti', 'regular': r'$r=1/2$', 'golden': r'$r=\tau^{-2}$', 'plastic': r'$r=\rho^{-3}$', 'r0.3': r'$r=0.3$',
       'golden-side': r'$r=\tau^{-2}$, random side', 'largest-uniform': r'$r\sim U(0,1)$', 'balanced': 'balanced', 'SR': 'SR'}
# short legend names
LEG = {'golden-avoid': 'golden, anti-aligned', '(5,1)': '(5,1)', '(5,1)-avoid': '(5,1), anti-aligned', '(3,2)': 'plastic (3,2)',
       '(3,2)-avoid': 'plastic, anti-aligned', 'uniform': 'uniform split', 'golden': 'golden', 'golden-side': 'golden,\nrandom side',
       'plastic51-avoid': '(5,1), anti-aligned', 'r=0.3': r'$r=0.3$', '(2,1)': 'golden (2,1)', '(3,1)': '(3,1)', '(4,1)': '(4,1)', 'regular': 'periodic', 'golden': 'golden', 'plastic': 'plastic', 'r0.3': r'$r=0.3$',
       'golden-side': 'golden, rnd side', 'largest-uniform': 'uniform split', 'balanced': 'balanced', 'SR': 'SR',
       'supergolden': 'Pisot (3,1)', 'theta4': 'Pisot (4,1)'}


from matplotlib.lines import Line2D
TAU = qdiv.TAU
def panels3():
    fig = plt.figure(figsize=(7.0, 2.35))
    ax = [fig.add_axes([0.08 + 0.255 * i, 0.18, 0.175, 0.74]) for i in range(3)]
    for a, l in zip(ax, 'abc'):
        a.text(-0.4, 1.0, '(%s)' % l, transform=a.transAxes, fontsize=11, fontweight='bold')
    return fig, ax


TW, CW = 6.76, 3.26                      # OUP template text and column widths (in)
S = '../smilansky/results/'
def lab(a, l):
    a.text(-0.13, 1.03, '(%s)' % l, transform=a.transAxes, fontsize=9, fontweight='bold', va='bottom', ha='left')
def grid4(h):
    fig, ax = plt.subplots(2, 2, figsize=(TW, h))
    plt.subplots_adjust(left=0.085, right=0.75, bottom=0.085, top=0.95, wspace=0.34, hspace=0.36)
    ax = ax.ravel()
    for a, l in zip(ax, 'abcd'): lab(a, l)
    return fig, ax

# ---- Fig 1: six members, 2 x 3, one title per panel (column width)
T = 233
RULE1 = [('(a) $r_0=1/2$', ('largest', 0.5, 'perp'), None),
         (r'(b) $\tau^{-2}$ aligned', ('largest', TAU ** -2, 'perp'), None),
         (r'(c) $\tau^{-2}$ anti', ('largest', ('avoid', TAU ** -2, 'low'), 'perp'), None),
         (r'(d) $\tau^{-2}$ random', ('largest', ('side', TAU ** -2), 'perp'), None),
         (r'(e) $r\sim U(0,1)$', ('largest', 'uniform', 'perp'), None),
         ('(f) SR', None, 'SR')]
fig, ax = plt.subplots(2, 3, figsize=(CW, 2.5))
plt.subplots_adjust(left=0.01, right=0.99, bottom=0.01, top=0.92, wspace=0.08, hspace=0.24)
for a, (tit, rule, nm) in zip(ax.ravel(), RULE1):
    g = qdiv.run(T, rule, seed=2) if rule else divisions.run(T, 3, nm)
    a.add_collection(LineCollection(np.stack([g['A'], g['B']], 1), colors='k', linewidths=0.35))
    a.plot([0, 1, 1, 0, 0], [0, 0, 1, 1, 0], 'k', lw=0.7)
    a.set_xlim(-0.01, 1.01); a.set_ylim(-0.01, 1.01); a.set_aspect('equal'); a.axis('off')
    a.set_title(tit, fontsize=8, pad=3, loc='left')
plt.savefig('fig1.pdf'); plt.close()

# ---- shared colours: one colour per split in every panel and figure
C = {'(2,1)': '#c0392b', '(3,1)': '#e67e22', '(4,1)': '#d4a017', '(5,1)': '#16a085', '(3,2)': '#8e44ad',
     'np': '0.6', '(5,2)': '#2c3e50', '(5,4)': '#e84393', '(6,5)': '#8b5a2b', 'r0.3': '#2980b9', 'shuf': '#85c1e9',
     'side': '#27ae60', 'uniform': 'k'}
def L(c, ls='-', **k): return Line2D([], [], color=c, ls=ls, lw=1.2, **k)
def side_legend(fig, h, l, pad=0.005, top=0.95):
    """Legend in a right-hand column, top-aligned with the upper panels; panels widened so the legend
    ends at the right edge (no empty margin)."""
    x0 = 0.765
    leg = fig.legend(h, l, loc='upper left', bbox_to_anchor=(x0, top), borderaxespad=0, borderpad=0,
                     fontsize=7, handlelength=2.2, labelspacing=0.55)
    fig.canvas.draw()
    w = leg.get_window_extent().transformed(fig.transFigure.inverted()).width
    gap = 1 - pad - (x0 + w)
    fig.subplots_adjust(right=0.75 + gap); leg.set_bbox_to_anchor((x0 + gap, top))

# ---- Fig 2: order. (a) 1D Bragg weight, (b) 2D Bragg weight, (c) number variance, (d) sample dependence
fig, ax = grid4(4.6)
od = json.load(open(R + 'oned.json'))
def p1(nm, c, st='o-'):
    d = [o for o in od if o['case'] == nm]
    ax[0].plot([o['N'] for o in d], [o['Imax'] for o in d], st, ms=3, color=c)
for nm in ('(2,1)', '(3,1)', '(4,1)', '(5,1)', '(3,2)'): p1(nm, C[nm])
for nm in ('(4,3)', '(5,3)'): p1(nm, C['np'], 's-')
p1('r=0.3', C['r0.3'], 'v-')
Nn = np.array([1e3, 3e4]); ax[0].plot(Nn, 0.3 / Nn, 'k-', lw=0.5)
ax[0].text(2e3, 3e-5, r'$\propto N^{-1}$', fontsize=8, va='top')
ax[0].set_xscale('log'); ax[0].set_yscale('log'); ax[0].set_xlabel('$N$'); ax[0].set_ylabel(r'$I_{\max}$, one dimension')
b2 = json.load(open(R + 'bragg2.json'))
STY = {'golden': (C['(2,1)'], 'o-'), 'golden-avoid': (C['(2,1)'], 'D--'), 'golden-side': (C['side'], 'o-'),
       '(5,1)': (C['(5,1)'], 'o-'), '(5,1)-avoid': (C['(5,1)'], 'D--'), '(3,2)': (C['(3,2)'], 'o-'),
       '(3,2)-avoid': (C['(3,2)'], 'D--'), 'r0.3': (C['r0.3'], 'v-'), 'uniform': (C['uniform'], 's:')}
for nm, (c, st) in STY.items():
    d = [o for o in b2 if o['rule'] == nm]
    if d: ax[1].plot([o['T'] for o in d], [o['Imax'] for o in d], st, ms=3, color=c, mfc=c if 'avoid' not in nm else 'w')
Tt = np.array([3e3, 3e4]); ax[1].plot(Tt, 1.0 / Tt, 'k-', lw=0.5); ax[1].text(4e3, 5e-5, r'$\propto T^{-1}$', fontsize=8, va='top')
ax[1].set_xscale('log'); ax[1].set_yscale('log'); ax[1].set_xlabel('$T$'); ax[1].set_ylabel(r'$I_{\max}$, two dimensions')
V = json.load(open(S + 'variance.json'))
CV = [('(2,1)', C['(2,1)'], '-'), ('(4,1)', C['(4,1)'], '-'), ('(5,1)', C['(5,1)'], '-'), ('(5,2)', C['(5,2)'], '-'),
      ('(5,3)', C['np'], '-'), ('(6,5)', C['(6,5)'], '-'), ('generic a=0.3', C['r0.3'], '-'), ('generic a=0.3 shuffled', C['shuf'], '--')]
for nm, c, ls in CV:
    v = V[nm]; ax[2].loglog(v['L'], np.maximum(v['var'], 1e-3), ls, color=c)
ax[2].set_xlabel('window $L$ (mean spacings)'); ax[2].set_ylabel(r'number variance $\sigma^2(L)$')
Rb = json.load(open(S + 'robust.json'))
CR = {'generic a=0.3': C['r0.3'], '(5,4)': C['(5,4)'], '(2,1)': C['(2,1)']}
for key, v in Rb.items():
    ax[3].loglog(v['L'], np.maximum(v['var'], 1e-3), '-', color=CR[key.split('|')[0]], lw=0.8)
ax[3].set_xlabel('window $L$ (mean spacings)'); ax[3].set_ylabel(r'$\sigma^2(L)$, six samples')
h = [L(C['(2,1)']), L(C['(3,1)']), L(C['(4,1)']), L(C['(5,1)']), L(C['(3,2)']), L(C['np']), L(C['(5,2)']),
     L(C['(5,4)']), L(C['(6,5)']), L(C['r0.3']), L(C['shuf'], '--'), L(C['side']), L(C['uniform'], ':'),
     L('k', marker='o', ms=3.5), L('k', '--', marker='D', ms=3.5, mfc='w')]
l = ['golden (2,1)', '(3,1)', '(4,1)', '(5,1)', 'plastic (3,2)', '(4,3), (5,3)', '(5,2)', '(5,4)', '(6,5)',
     '$r_0=0.3$', '$r_0=0.3$ gaps,\nshuffled', 'golden,\nrandom side', 'uniform split', 'aligned', 'anti-aligned']
side_legend(fig, h, l)
plt.savefig('fig2.pdf'); plt.close()

# ---- Fig 3: elasticity. (a) spanning lines, (b) pinned ceiling + rigid index, (c) share collapse, (d) share vs T
fig, ax = grid4(4.6)
ce = json.load(open(R + 'ceiling.json'))
SC = {'golden': (C['(2,1)'], 'o-'), 'r0.3': (C['r0.3'], 'v-'), 'golden-side': (C['side'], 'o-'),
      'golden-avoid': (C['(2,1)'], 'D--'), 'plastic51-avoid': (C['(5,1)'], 'D--'), 'uniform': (C['uniform'], 's:')}
for nm, (c, st) in SC.items():
    Ts = sorted(set(o['T'] for o in ce if o['rule'] == nm))
    m = [np.mean([o['m'] for o in ce if o['rule'] == nm and o['T'] == T]) for T in Ts]
    nx = [np.mean([o['nmax_x'] for o in ce if o['rule'] == nm and o['T'] == T]) for T in Ts]
    mf = c if 'avoid' not in nm else 'w'
    ax[0].plot(Ts, m, st, ms=3, color=c, mfc=mf); ax[1].plot(Ts, nx, st, ms=3, color=c, mfc=mf)
Tg = np.array([1e3, 1e6]); ax[0].plot(Tg, 1.6 * Tg ** 0.5, 'k-', lw=0.5); ax[0].text(1.5e4, 500, r'$T^{1/2}$', fontsize=8)
ax[1].plot(Tg, 1.45 * Tg ** 0.25, 'k-', lw=0.5); ax[1].text(2e3, 22, r'$T^{1/4}$', fontsize=8)
ax[0].set_xscale('log'); ax[0].set_yscale('log'); ax[0].set_xlabel('$T$'); ax[0].set_ylabel('spanning lines $m$')
ax[1].set_xscale('log'); ax[1].set_yscale('log'); ax[1].set_xlabel('$T$'); ax[1].set_ylabel(r'index $n_{\max,x}$, $n_x$')
m3 = json.load(open(R + 'mech3.json'))
M3 = {'golden': (C['(2,1)'], 'o'), 'golden-avoid': (C['(2,1)'], 'D'), '(5,1)-avoid': (C['(5,1)'], 'D'),
      '(3,2)-avoid': (C['(3,2)'], 'D'), 'uniform': (C['uniform'], 's')}
def m3get(nm, rho, key):
    Ts = sorted(set(o['T'] for o in m3 if o['rule'] == nm))
    return Ts, [np.mean([o[key] for o in m3 if o['rule'] == nm and o['T'] == T and o['rho_t'] == rho and o['model'] == 'EB']) for T in Ts]
for nm in ('golden', 'golden-avoid', 'uniform'):
    c, mk = M3[nm]; Ts, nx = m3get(nm, 0.1, 'n_x')
    ax[1].plot(Ts, nx, '-.', marker=mk, ms=3, color=c, mfc=c if 'avoid' not in nm else 'w', lw=0.9)
for nm, (c, mk) in M3.items():
    mf = c if 'avoid' not in nm else 'w'
    for rho in (0.05, 0.1, 0.2):
        Ts, s = m3get(nm, rho, 'pin_ratio'); s = np.array(s); x = rho ** 2 * np.sqrt(Ts)
        ax[2].plot(x, s / (1 - s), mk, ms=3, color=c, mfc=mf, ls='none')
    Ts, s = m3get(nm, 0.1, 'pin_ratio')
    ax[3].plot(Ts, s, mk + ('--' if 'avoid' in nm else ':' if nm == 'uniform' else '-'), ms=3, color=c, mfc=mf)
xg = np.array([0.02, 6]); ax[2].plot(xg, 0.17 / xg, 'k-', lw=0.5); ax[2].text(0.03, 0.06, r'$\propto x^{-1}$', fontsize=8)
ax[2].set_xscale('log'); ax[2].set_yscale('log'); ax[2].set_xlabel(r'$x=\bar\rho^{2}T^{1/2}$'); ax[2].set_ylabel(r'$s/(1-s)$', labelpad=1)
ax[3].set_xscale('log'); ax[3].set_xlabel('$T$'); ax[3].set_ylabel(r'stretching share $s$, $\bar\rho=0.1$'); ax[3].set_ylim(0, 1.05)
h = [L(C['(2,1)']), L(C['(5,1)']), L(C['(3,2)']), L(C['r0.3']), L(C['side']), L(C['uniform'], ':'),
     L('k', marker='o', ms=3.5), L('k', '--', marker='D', ms=3.5, mfc='w'), L('k', '-.')]
l = ['golden (2,1)', '(5,1)', 'plastic (3,2)', '$r_0=0.3$', 'golden,\nrandom side', 'uniform split',
     'aligned', 'anti-aligned', 'rigid joints,\n' + r'$\bar\rho=0.1$ (b)']
side_legend(fig, h, l)
plt.savefig('fig3.pdf'); plt.close()
print('ok')
