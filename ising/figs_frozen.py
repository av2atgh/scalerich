"""fig9.pdf (p<0, area-weighted partition) and fig10.pdf (frozen domains). Needs ../spinglass/results. python figs_frozen.py .031 .228 1.49 .4 (q_c, f*, A, B of spinglass/rc_shape.py)"""
import sys, os, re, numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt, matplotlib.ticker
SG = os.path.abspath('../spinglass'); HERE = os.getcwd(); os.chdir(SG); sys.path.insert(0, SG); import warnings; warnings.simplefilter('ignore')
from cells import partition; from frozen_geom import leaves
import rc_end_core as rc
plt.rcParams.update({'font.size': 10, 'axes.labelsize': 10.5, 'legend.fontsize': 8.5, 'xtick.labelsize': 9, 'ytick.labelsize': 9, 'legend.frameon': False, 'font.family': 'STIXGeneral', 'mathtext.fontset': 'stix', 'lines.markersize': 4})
W = 7.06; qc, rs, A, BB = map(float, sys.argv[1:5]); lab = lambda ax, s, t='': (ax.set_title(f'({s})', loc='left', fontweight='bold', fontsize=11), ax.set_title(t, fontsize=10)); out = lambda f, n: (f.tight_layout(), f.savefig(f'{HERE}/fig{n}.pdf'), f.savefig(f'/private/tmp/claude-501/s/564898408929/scratchpad/f{n}.png', dpi=90))
# ---- p<0
D = {}; NU = .27
for R in (8, 12, 16, 24, 32, 48, 64):
    z = np.load(f'results/exact_af_{R}_0.npz'); k = [not ((b := partition(R, R*10**5+i))[:, 1]-b[:, 0] == R).any() for i in range(len(z['dF']))]; T = z['T']; X = abs(z['dF'][k]); X = X[np.isfinite(X[:, (T == 0) | (T > (.16 if R <= 16 else .23))]).all(1)]; D[R] = X.mean(0), X.std(0)/len(X)**.5
fig, (a, b) = plt.subplots(1, 2, figsize=(W, 3.3)); cm = plt.cm.viridis(np.linspace(0, .85, 7)); Rs = list(D)
for c, i in zip(plt.cm.plasma(np.linspace(0, .85, 5)), (0, 3, 5, 6, 7)):
    Q = [R for R in Rs if D[R][0][i] > 3e-3]; a.errorbar(Q, [D[R][0][i] for R in Q], [D[R][1][i] for R in Q], fmt='o-', color=c, label=f'{T[i]:.2f}' if i else '0')
a.set_xscale('log'); a.set_yscale('log'); a.set_xticks(Rs, [str(R) for R in Rs]); a.minorticks_off(); a.set_ylim(8e-3, 1.7); a.set_xlabel(r'$L/\ell$'); a.set_ylabel(r'$\langle|\Delta F|\rangle$'); a.legend(title=r'$1/|\kappa|$', loc='lower left'); lab(a, 'a')
for c, R in zip(cm, Rs):
    k = (T > (.16 if R <= 16 else .23)) & (T < .7); b.errorbar(T[k]*R**NU, D[R][0][k]/T[k], D[R][1][k]/T[k], fmt='o', color=c, label=str(R))
b.set_xscale('log'); b.set_yscale('log'); b.set_xticks([.3, .5, 1, 2], ['0.3', '0.5', '1', '2']); b.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter()); b.set_xlabel(r'$|\kappa|^{-1}(L/\ell)^{1/\nu}$'); b.set_ylabel(r'$|\kappa|\,\langle|\Delta F|\rangle$'); b.legend(title=r'$L/\ell$', loc='lower left', ncol=2); lab(b, 'b'); out(fig, 9)
# ---- frozen domains
fig, ax = plt.subplots(3, 2, figsize=(W, 9.1), height_ratios=[1.12, 1, 1]); ax = ax.ravel()
for x, q, s, l in ((ax[0], .02, 3, 'a'), (ax[1], .2, 5, 'b')):
    k = s
    while True:                # an example near the average live area, without a domain larger than 15% of the sample
        B, C, fr, _ = leaves(32., q, k, 100000); ar = (B[:, 1]-B[:, 0])*(B[:, 3]-B[:, 2])/1024
        if ar.max() < .15 and abs(ar[~fr].sum()/{.02: .768, .2: .07}[q]-1) < .3: break
        k += 1
    for (x0, x1, y0, y1), f in zip(B, fr): x.add_patch(plt.Rectangle((x0, y0), x1-x0, y1-y0, fc='#f4a582' if f else 'w', ec='k', lw=.35))
    x.set_xlim(0, 32); x.set_ylim(0, 32); x.set_aspect('equal'); x.set_xticks([]); x.set_yticks([]); lab(x, l, f'$q={q}$')
P = {}
for f in sorted(os.listdir('results')):
    if re.match(r'geom_.*txt', f):
        for L in open('results/'+f):
            if m := re.match(r'q ([\d.]+)', L): q = float(m[1])
            elif m := re.match(r'\s+R\s+(\d+) n\s+(\d+) span ([\d.]+) P_frozen ([\d.]+)', L):
                if int(m[2]) > P.get((q, int(m[1])), (0, 0))[0]: P[q, int(m[1])] = int(m[2]), float(m[4])
c = ax[2]
for col, q in zip(plt.cm.viridis(np.linspace(0, .9, 7)), (.02, .03, .04, .05, .06, .08, .12)):
    R = [r for z, r in sorted(P) if z == q]; y = np.array([P[q, r][1] for r in R]); e = np.array([(max(P[q, r][1]*(1-P[q, r][1]), 0)/P[q, r][0])**.5 for r in R]); c.errorbar(R, y, e, fmt='o-', color=col, label=f'{q}')
c.set_xscale('log', base=2); c.set_xticks([16, 64, 256, 1024], ['16', '64', '256', '1024']); c.set_xlabel(r'$L/\ell$'); c.set_ylabel(r'$\Pi$'); c.legend(title='$q$', loc='upper right', bbox_to_anchor=(1, .93), ncol=1, fontsize=7.5); c.set_xlim(13, 20000); lab(c, 'c')
d = ax[3]; E = rc.line(64); q = np.array([e[0] for e in E]); d.errorbar(q, [e[1] for e in E], [e[2] for e in E], fmt='o', color='#b2182b'); g = np.linspace(0, qc, 300); d.plot(g, rs+A*np.sqrt(qc-g)+BB*(qc-g), color='#b2182b'); d.plot([qc], [rs], 'o', mfc='w', color='#b2182b'); d.axvline(qc, color='k', lw=.8, ls=':')
d.set_xlim(0, .06); d.set_ylim(0, .55); d.set_xlabel('$q$'); d.set_ylabel('$f$'); d.text(.045, .3, 'frozen domains\nconnected', ha='center'); d.text(.014, .15, 'live region\nconnected', ha='center'); lab(d, 'd')
e = ax[4]
import glob
for col, m, rule, nm in (('#2166ac', 's', 'side', '0'), ('#4393c3', 'o', 'frozen0.02', '0.02'), ('#f4a582', '^', 'frozen0.1', '0.1'), ('#b2182b', 'v', 'frozen0.2', '0.2')):
    r_, t_, s_ = [], [], []
    for R in (8, 16, 32, 64):
        V = []
        for f in glob.glob(f'results/ferro_{rule}_{R}_*.npz'):
            z = np.load(f); T = z['T']
            if rule in ('frozen0.1', 'frozen0.2') and T[-1] < 50: continue
            for x in z['D']:
                k = np.isfinite(x); t, x = np.log(T[k]), x[k]
                V.append(np.exp(np.interp(0, 1-x, t)) if x[0] > 1 > x[-1] else np.exp(t[0]) if x[0] <= 1 else np.exp(t[-1]))
        if len(V) > 15 and np.median(V) > 1.02*np.exp(np.median([np.log(T[np.isfinite(x)][0]) for x in z['D']])): V = np.array(V); r_.append(R); t_.append(np.median(V)); s_.append(np.std([np.median(np.random.default_rng(i).choice(V, len(V))) for i in range(200)]))
    print('p>0', nm, r_, np.round(t_, 2), np.round(s_, 2)); e.errorbar(r_, t_, s_, fmt=m+'-', color=col, label=nm)
e.set_xscale('log', base=2); e.set_yscale('log'); e.set_xticks([8, 16, 32, 64], ['8', '16', '32', '64']); e.set_yticks([2, 5, 10, 20], ['2', '5', '10', '20']); e.minorticks_off(); e.set_xlabel(r'$L/\ell$'); e.set_ylabel(r'$1/\kappa^*$'); e.legend(title='$q$', loc='upper left'); lab(e, 'e', '$p>0$')
h = ax[5]
for col, m, q in (('#4393c3', 'o', '0.02'), ('#92c5de', 'D', '0.05'), ('#b2182b', 'v', '0.2')):
    X = [(int(L.split()[1]), float(L.split('median')[1].split()[3])) for L in open(f'results/growth_frozen{q}.txt') if L.startswith('  R')]; h.plot(*zip(*X), m+'-', color=col, label=q)
h.set_xscale('log', base=2); h.set_yscale('log'); h.set_xticks([8, 16, 32], ['8', '16', '32']); h.minorticks_off(); h.set_xlabel(r'$L/\ell$'); h.set_ylabel(r'median $|\Delta F|$, $1/|\kappa|=2$'); h.legend(title='$q$', loc='lower left'); lab(h, 'f', '$p<0$'); out(fig, 10)
