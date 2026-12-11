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
       '(3,2)-avoid': 'plastic, anti-aligned', 'uniform': 'uniform split', 'golden': 'golden', 'golden-side': 'golden, random side',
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
    plt.subplots_adjust(left=0.085, right=0.985, bottom=0.085, top=0.95, wspace=0.27, hspace=0.36)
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

# ---- Fig 2: order. (a) 1D Bragg weight, (b) 2D Bragg weight, (c) number variance, (d) sample dependence
fig, ax = grid4(4.6)
od = json.load(open(R + 'oned.json'))
C1 = {'(2,1)': '#c0392b', '(3,1)': '#e67e22', '(4,1)': '#d4a017', '(5,1)': '#16a085', '(3,2)': '#8e44ad'}
L1 = {'(2,1)': 'golden (2,1)', '(3,1)': '(3,1)', '(4,1)': '(4,1)', '(5,1)': '(5,1)', '(3,2)': 'plastic (3,2)'}
for nm, c in C1.items():
    d = [o for o in od if o['case'] == nm]
    ax[0].plot([o['N'] for o in d], [o['Imax'] for o in d], 'o-', ms=3, color=c, label=L1[nm])
for j, nm in enumerate(('(4,3)', '(5,3)')):
    d = [o for o in od if o['case'] == nm]
    ax[0].plot([o['N'] for o in d], [o['Imax'] for o in d], 's:', ms=2.5, color='0.55', label='not Pisot' if j == 0 else None)
d = [o for o in od if o['case'] == 'r=0.3']
ax[0].plot([o['N'] for o in d], [o['Imax'] for o in d], 'v--', ms=2.5, color='#2980b9', label=r'$r_0=0.3$')
Nn = np.array([1e3, 3e4]); ax[0].plot(Nn, 0.3 / Nn, 'k-', lw=0.5)
ax[0].text(2e3, 3e-5, r'$\propto N^{-1}$', fontsize=8, va='top')
ax[0].set_xscale('log'); ax[0].set_yscale('log'); ax[0].set_xlabel('$N$'); ax[0].set_ylabel(r'$I_{\max}$, one dimension')
ax[0].legend(loc='lower right', fontsize=6.5, handlelength=1.8, ncol=2, columnspacing=1.0)
ax[0].set_ylim(1e-9, 3)
b2 = json.load(open(R + 'bragg2.json'))
STY = {'golden': ('#c0392b', 'o-', 'golden, aligned'), 'golden-avoid': ('#d35400', 'D-', 'golden, anti-aligned'),
       'golden-side': ('#27ae60', 'o-', 'golden, random side'),
       '(5,1)': ('#16a085', 'o-', '(5,1), aligned'), '(5,1)-avoid': ('#16a085', 'D--', '(5,1), anti-aligned'),
       '(3,2)': ('#8e44ad', 'o-', 'plastic, aligned'), '(3,2)-avoid': ('#8e44ad', 'D--', 'plastic, anti-aligned'),
       'r0.3': ('#2980b9', 'v--', r'$r_0=0.3$, aligned'), 'uniform': ('#7f8c8d', 's:', 'uniform split')}
for nm, (c, st, lb) in STY.items():
    d = [o for o in b2 if o['rule'] == nm]
    if d: ax[1].plot([o['T'] for o in d], [o['Imax'] for o in d], st, ms=3, color=c, mfc=c if 'avoid' not in nm else 'w', label=lb)
Tt = np.array([3e3, 3e4]); ax[1].plot(Tt, 1.0 / Tt, 'k-', lw=0.5); ax[1].text(4e3, 5e-5, r'$\propto T^{-1}$', fontsize=8, va='top')
ax[1].set_xscale('log'); ax[1].set_yscale('log'); ax[1].set_xlabel('$T$'); ax[1].set_ylabel(r'$I_{\max}$, two dimensions')
ax[1].set_ylim(1e-10, 3)
ax[1].legend(loc='lower right', fontsize=6.5, handlelength=1.8, ncol=2, columnspacing=1.0)
V = json.load(open(S + 'variance.json'))
CV = [('(2,1)', '#c0392b', '-'), ('(4,1)', '#d4a017', '-'), ('(5,1)', '#16a085', '-'), ('(5,2)', '#2c3e50', '-'),
      ('(5,3)', '#7f8c8d', '-'), ('(6,5)', '#8e44ad', '-'), ('generic a=0.3', '#2980b9', '-'), ('generic a=0.3 shuffled', '0.6', '--')]
LV = {'generic a=0.3': r'$r_0=0.3$', 'generic a=0.3 shuffled': '$r_0=0.3$ gaps,\nshuffled'}
for nm, c, ls in CV:
    v = V[nm]; ax[2].loglog(v['L'], np.maximum(v['var'], 1e-3), ls, color=c, label=LV.get(nm, nm))
ax[2].set_xlabel('window $L$ (mean spacings)'); ax[2].set_ylabel(r'number variance $\sigma^2(L)$')
ax[2].set_ylim(1e-2, 1e10); ax[2].legend(loc='upper left', fontsize=7, handlelength=1.8, ncol=2)
Rb = json.load(open(S + 'robust.json'))
CR = {'generic a=0.3': '#2980b9', '(5,4)': '#8e44ad', '(2,1)': '#c0392b'}
LR = {'generic a=0.3': r'$r_0=0.3$', '(5,4)': '(5,4)', '(2,1)': 'golden (2,1)'}
for key, v in Rb.items():
    nm = key.split('|')[0]
    ax[3].loglog(v['L'], np.maximum(v['var'], 1e-3), '-', color=CR[nm], lw=0.8, label=LR[nm] if key.endswith('|19|0.0') else None)
ax[3].set_xlabel('window $L$ (mean spacings)'); ax[3].set_ylabel(r'$\sigma^2(L)$, six samples')
ax[3].set_ylim(1e-2, 1e10); ax[3].legend(loc='upper left', fontsize=7, handlelength=1.8)
plt.savefig('fig2.pdf'); plt.close()

# ---- Fig 3: elasticity. (a) spanning lines, (b) pinned ceiling + rigid index, (c) share collapse, (d) share vs T
fig, ax = grid4(4.6)
ce = json.load(open(R + 'ceiling.json'))
SC = {'golden': ('#c0392b', 'o-', 'golden, aligned'), 'r0.3': ('#2980b9', 'v--', r'$r_0=0.3$, aligned'),
      'golden-side': ('#27ae60', 'o-', 'golden, random side'), 'golden-avoid': ('#d35400', 'D-', 'golden, anti-aligned'),
      'plastic51-avoid': ('#16a085', 'D--', '(5,1), anti-aligned'), 'uniform': ('#7f8c8d', 's:', 'uniform split')}
for nm, (c, st, lb) in SC.items():
    Ts = sorted(set(o['T'] for o in ce if o['rule'] == nm))
    m = [np.mean([o['m'] for o in ce if o['rule'] == nm and o['T'] == T]) for T in Ts]
    nx = [np.mean([o['nmax_x'] for o in ce if o['rule'] == nm and o['T'] == T]) for T in Ts]
    mf = c if 'avoid' not in nm else 'w'
    ax[0].plot(Ts, m, st, ms=3, color=c, mfc=mf, label=lb); ax[1].plot(Ts, nx, st, ms=3, color=c, mfc=mf)
Tg = np.array([1e3, 1e6]); ax[0].plot(Tg, 1.6 * Tg ** 0.5, 'k-', lw=0.5); ax[0].text(1.5e4, 500, r'$T^{1/2}$', fontsize=8)
ax[1].plot(Tg, 1.45 * Tg ** 0.25, 'k-', lw=0.5); ax[1].text(2e3, 22, r'$T^{1/4}$', fontsize=8)
ax[0].set_xscale('log'); ax[0].set_yscale('log'); ax[0].set_xlabel('$T$'); ax[0].set_ylabel('spanning lines $m$')
ax[0].set_ylim(0.5, 1e5); ax[0].legend(loc='upper left', fontsize=7, handlelength=1.8, ncol=2)
ax[1].set_xscale('log'); ax[1].set_yscale('log'); ax[1].set_xlabel('$T$'); ax[1].set_ylabel(r'index $n_{\max,x}$, $n_x$')
ax[1].plot([], [], 'k:', marker='s', ms=3.5, label=r'rigid joints, $\bar\rho=0.1$'); ax[1].legend(loc='upper left', fontsize=7)
m3 = json.load(open(R + 'mech3.json'))
M3 = {'golden': ('#c0392b', 'o', 'golden, aligned'), 'golden-avoid': ('#d35400', 'D', 'golden, anti-aligned'),
      '(5,1)-avoid': ('#16a085', 'D', '(5,1), anti-aligned'), '(3,2)-avoid': ('#8e44ad', 'D', 'plastic, anti-aligned'),
      'uniform': ('#7f8c8d', 's', 'uniform split')}
def m3get(nm, rho, key):
    Ts = sorted(set(o['T'] for o in m3 if o['rule'] == nm))
    return Ts, [np.mean([o[key] for o in m3 if o['rule'] == nm and o['T'] == T and o['rho_t'] == rho and o['model'] == 'EB']) for T in Ts]
for nm in ('golden', 'golden-avoid', 'uniform'):
    c, mk, _ = M3[nm]; Ts, nx = m3get(nm, 0.1, 'n_x')
    ax[1].plot(Ts, nx, ':', marker='s', ms=3.5, color=c, mfc=c if 'avoid' not in nm else 'w')
for nm, (c, mk, lb) in M3.items():
    for rho in (0.05, 0.1, 0.2):
        Ts, s = m3get(nm, rho, 'pin_ratio'); s = np.array(s); x = rho ** 2 * np.sqrt(Ts)
        ax[2].plot(x, s / (1 - s), mk, ms=3, color=c, mfc=c if 'avoid' not in nm else 'w', ls='none')
    Ts, s = m3get(nm, 0.1, 'pin_ratio')
    ax[3].plot(Ts, s, mk + '-', ms=3, color=c, mfc=c if 'avoid' not in nm else 'w', label=lb)
xg = np.array([0.02, 6]); ax[2].plot(xg, 0.17 / xg, 'k-', lw=0.5); ax[2].text(0.03, 0.06, r'$\propto x^{-1}$', fontsize=8)
ax[2].set_xscale('log'); ax[2].set_yscale('log'); ax[2].set_xlabel(r'$x=\bar\rho^{2}T^{1/2}$'); ax[2].set_ylabel(r'$s/(1-s)$', labelpad=1)
ax[3].set_xscale('log'); ax[3].set_xlabel('$T$'); ax[3].set_ylabel(r'stretching share $s$, $\bar\rho=0.1$'); ax[3].set_ylim(0, 1.05)
ax[3].legend(loc='upper right', fontsize=6.5, handlelength=1.8, ncol=2, columnspacing=1.0, bbox_to_anchor=(1.0, 0.93))
plt.savefig('fig3.pdf'); plt.close()
print('ok')
