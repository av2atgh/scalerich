"""Figure for the Smilansky applied-physics probe: (a) number variance, (b) S(k), (c) sample dependence of sigma^2(L),
(d) pair correlation, generic split vs random stack with the same gaps."""
import numpy as np, json, glob, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
D = __file__.rsplit('/', 1)[0]; V = json.load(open(D + '/results/variance.json')); P = json.load(open(D + '/results/lyap2.json'))['g(r)']
show = {'(2,1)': 'C0', '(4,1)': 'C1', '(5,1)': 'C2', '(5,2)': 'C3', '(5,3)': 'C4', '(6,5)': 'C5',
        'generic a=0.3': 'k', 'generic a=0.3 shuffled': '0.6'}
lab = lambda n: n.replace('generic a=0.3 shuffled', 'random stack, same gaps').replace('generic a=0.3', r'generic $\alpha=0.3$')
fig, ax = plt.subplots(1, 4, figsize=(17, 4.2))
for n, c in show.items():
    v = V[n]; ls = '--' if 'shuffled' in n else '-'
    ax[0].loglog(v['L'], np.maximum(v['var'], 1e-3), ls, color=c, label=lab(n))
    k = np.array(v['k']); S = np.array(v['S']); ok = np.isfinite(S) & (S > 0)
    ax[1].loglog(k[ok], S[ok], ls, color=c, label=lab(n))
ax[0].set_xlabel('window $L$ (mean spacings)'); ax[0].set_ylabel(r'number variance $\sigma^2(L)$'); ax[0].legend(fontsize=7, frameon=False)
ax[1].axhspan(1e-10, 3e-8, color='0.92', zorder=0); ax[1].set_xlabel('$k$ (1/mean spacing)'); ax[1].set_ylabel('$S(k)$, log-bin average')
R = json.load(open(D + '/results/robust.json'))
for key, v in R.items():
    nm = key.split('|')[0]; c = {'generic a=0.3': 'k', '(5,4)': 'C5', '(2,1)': 'C0'}[nm]
    ax[2].loglog(v['L'], np.maximum(v['var'], 1e-3), '-', color=c, lw=0.9, alpha=0.8,
                 label=lab(nm) if key.endswith('|19|0.0') else None)
ax[2].set_xlabel('window $L$ (mean spacings)'); ax[2].set_ylabel(r'$\sigma^2(L)$, six samples ($N$, threshold phase)')
ax[2].legend(fontsize=7, frameon=False)
r = np.array(P['r']); ax[3].plot(r, P['kak'], 'k-', lw=0.6, label=lab('generic a=0.3'))
ax[3].plot(r, P['shuffled'], '-', color='C1', lw=1, label=lab('generic a=0.3 shuffled'))
ax[3].set_xlim(0, 12); ax[3].set_ylim(0, 4); ax[3].set_xlabel('$r$ (mean spacings)'); ax[3].set_ylabel('$g(r)$'); ax[3].legend(fontsize=7, frameon=False)
for a, t in zip(ax, 'abcd'): a.text(0.02, 0.95, f'({t})', transform=a.transAxes, fontweight='bold', va='top')
fig.tight_layout(); fig.savefig(D + '/results/smilansky_physics.pdf'); fig.savefig(D + '/results/smilansky_physics.png', dpi=130)
