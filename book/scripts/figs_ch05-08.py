"""Book figures for Chapters 5-8 (lengths and host ages, order, alignment, parallel division).

Run:  bio/.venv/bin/python book/scripts/figs_ch05-08.py [name ...]   (no name: all figures)
Data: fresh runs of beyond/divisions.py (SR and the six rules), classes/qdiv.py (fixed-ratio
rules) and bio/model/pargrow.py (parallel growth), plus stored results in classes/results,
bio/results and figs/cache_bst.npz. Printed numbers are quoted in the chapters.
"""
import os
import sys
import json
import math
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from bookstyle import *          # noqa: E402,F401
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.collections import LineCollection  # noqa: E402
from matplotlib.patches import Rectangle, Ellipse, FancyArrowPatch  # noqa: E402

sys.path.insert(0, os.path.join(REPO, 'beyond'))
sys.path.insert(0, os.path.join(REPO, 'classes'))
sys.path.insert(0, os.path.join(REPO, 'bio', 'model'))
import divisions as DIV          # noqa: E402
import qdiv as QD                # noqa: E402

CR = os.path.join(REPO, 'classes', 'results')
BR = os.path.join(REPO, 'bio', 'results')
TAU = (1 + 5 ** 0.5) / 2
SEQ = plt.get_cmap('Blues')      # one-hue sequential ramp for birth time


def frame(ax, lw=1.2):
    ax.plot([0, 1, 1, 0, 0], [0, 0, 1, 1, 0], color=INK, lw=lw, solid_capstyle='projecting', zorder=3)
    schematic(ax)
    ax.set_xlim(-0.02, 1.02); ax.set_ylim(-0.02, 1.02)


def draw_division(ax, r, n=None, color=INK, w0=1.4, w1=0.25, highlight=None):
    A, B = r['A'], r['B']
    n = len(A) if n is None else n
    segs = [(A[t, 0], A[t, 1], B[t, 0], B[t, 1]) for t in range(n)]
    walls(ax, segs, color=color, w0=w0, w1=w1)
    frame(ax)


def lengths(r):
    return np.hypot(*(r['B'] - r['A']).T)


# ----------------------------------------------------------------------------------------- Ch. 5
def ch05_births():
    """A: SR division coloured by birth time, an old wall and the walls that end on it.
    B: mean length of the wall born at t, times sqrt(t). C: density of wall lengths."""
    fig = plt.figure(figsize=(W, 1.85), layout='constrained')
    gs = fig.add_gridspec(1, 3, width_ratios=[1.0, 1.05, 1.05])
    a = fig.add_subplot(gs[0])
    r = DIV.run(300, seed=4, rule='SR')
    A, B = r['A'], r['B']; T = len(A)
    j = 0                                    # the first wall: the oldest and longest
    cols = [SEQ(0.35 + 0.6 * (1 - t / T)) for t in range(T)]
    lw = [0.3 + 1.3 * (1 - t / T) ** 2 for t in range(T)]
    stems = [t for t in range(T) if r['hostA'][t] == j or r['hostB'][t] == j]
    a.add_collection(LineCollection([(A[t], B[t]) for t in range(T)], colors=cols, linewidths=lw))
    a.add_collection(LineCollection([(A[t], B[t]) for t in stems], colors=C[1], linewidths=0.9, zorder=4))
    a.plot(*np.array([A[j], B[j]]).T, color=INK, lw=2.2, zorder=5, solid_capstyle='butt')
    frame(a); panel(a, 'A', x=0.0)
    # B, C: three realizations at T = 2e4
    T = 20000; L = []
    for s in range(3):
        L.append(lengths(DIV.run(T, seed=s, rule='SR')))
    L = np.array(L)
    t = np.arange(1, T + 1)
    edges = np.unique(np.logspace(0, np.log10(T), 28).astype(int))
    tc = np.sqrt(edges[:-1] * edges[1:])
    Ls = np.array([lengths(DIV.run(1000, seed=100 + s, rule='SR')) for s in range(150)])   # early steps
    m = np.array([(Ls[:, lo - 1:hi - 1] if hi <= 1000 else L[:, lo - 1:hi - 1]).mean()
                  for lo, hi in zip(edges[:-1], edges[1:])])
    b = fig.add_subplot(gs[1])
    b.semilogx(tc, m * np.sqrt(tc), 'o-', color=C[0], ms=3)
    cl = (L[:, 999:] * np.sqrt(t[999:])).mean()
    b.axhline(cl, color=MUTED, lw=0.7, ls='--')
    b.text(300, cl + 0.03, rf'$c_\ell={cl:.3f}$', fontsize=7, color=MUTED)
    b.set_xlabel('birth step $t$'); b.set_ylabel(r'$\langle\ell_t\rangle\,t^{1/2}$'); b.set_ylim(0.8, 1.3)
    panel(b, 'B')
    c = fig.add_subplot(gs[2])
    x = (L * np.sqrt(T)).ravel()
    bins = np.logspace(np.log10(0.05), np.log10(x.max()), 34)
    h, e = np.histogram(x, bins=bins, density=True); xc = np.sqrt(e[:-1] * e[1:])
    k = h > 0
    c.loglog(xc[k], h[k], 's', color=C[0], ms=3)
    xx = np.logspace(0.6, 2.0, 10); c.loglog(xx, 3.5 * xx ** -3, color=INK, lw=0.8)
    c.text(12, 0.012, r'$\propto\ell^{-3}$', fontsize=8)
    c.set_xlabel(r'wall length $\ell\,T^{1/2}$'); c.set_ylabel('density')
    panel(c, 'C')
    print('ch05_births: c_ell (t>=1000) =', round(cl, 3), '; <l_1> =', round(L[:, 0].mean(), 3))
    return save(fig, 'ch05_births')


def ch05_hostage():
    """A: density of ln(t/h) for late walls (P1 cache) against e^{-x/2}/2.
    B: P(h/t <= y), 2D (fresh) against y^{1/2}; 3D values (d3/exp_degree.py) against y^{1/3}."""
    fig, (a, b) = figure(1, 2, 1.95)
    z = np.load(os.path.join(REPO, 'figs', 'cache_bst.npz'))
    x = z['x'][z['late'] > 0]
    h, e = np.histogram(x, bins=np.linspace(0, 12, 31), density=True); xc = 0.5 * (e[:-1] + e[1:])
    a.semilogy(xc, h, 'o', color=C[0], ms=3, label='SR, $t>2000$')
    xx = np.linspace(0, 12, 100); a.semilogy(xx, 0.5 * np.exp(-xx / 2), color=INK, lw=0.9, label=r'$\frac{1}{2}e^{-x/2}$')
    a.set_xlabel(r'$x=\ln(t/h)$'); a.set_ylabel('density'); a.legend(loc='upper right'); panel(a, 'A')
    # 2D fresh
    T = 20000; ys = np.logspace(-3, 0, 31); P2 = []
    for s in range(3):
        r = DIV.run(T, seed=10 + s, rule='SR')
        t = np.arange(T)
        hh = np.concatenate([r['hostA'], r['hostB']]); tt = np.concatenate([t, t])
        k = (hh >= 0) & (tt > 2000)
        q = (hh[k] + 1) / (tt[k] + 1)
        P2.append([(q <= y).mean() for y in ys])
    P2 = np.mean(P2, 0)
    b.loglog(ys, P2, 'o', color=C[0], ms=3, label='plane, simulation')
    b.loglog(ys, ys ** 0.5, color=C[0], lw=0.9, ls='-')
    b.text(1.2e-3, 1.6e-2, r'$y^{1/2}$', color=C[0], fontsize=8)
    y3 = [1e-3, 1e-2, 0.1, 0.5]; p3 = [0.094, 0.217, 0.474, 0.803]
    b.loglog(y3, p3, 's', color=C[1], ms=4, label='space, simulation')
    b.loglog(ys, ys ** (1 / 3), color=C[1], lw=0.9, ls='--')
    b.text(1.2e-3, 0.14, r'$y^{1/3}$', color=C[1], fontsize=8)
    b.set_xlabel(r'$y$'); b.set_ylabel(r'$P(h/t\leq y)$')
    b.legend(loc='lower right'); panel(b, 'B')
    print('ch05_hostage: 2D P(h/t<=y) at y=1e-2,0.1,0.5:', np.round(np.interp([1e-2, 0.1, 0.5], ys, P2), 3))
    return save(fig, 'ch05_hostage')


def spans(r):
    A, B = r['A'], r['B']; T = len(A)
    pos = [[] for _ in range(T)]
    for t in range(T):
        for hh, P in ((r['hostA'][t], A[t]), (r['hostB'][t], B[t])):
            if hh >= 0:
                d = B[hh] - A[hh]; L2 = d @ d
                pos[hh].append(((P - A[hh]) @ d) / L2)
    out = []; owner = []
    for j in range(T):
        L = math.hypot(*(B[j] - A[j]))
        s = np.sort(np.r_[0.0, np.clip(pos[j], 0, 1), 1.0])
        sp = np.diff(s) * L
        out.append(sp[sp > 0]); owner.append(np.full((sp > 0).sum(), j))
    return np.concatenate(out), np.concatenate(owner)


def ch05_spans():
    """A-C: one old SR wall cut into spans as the division proceeds (T = 30, 120, 600).
    D: complementary distribution of span lengths for the six rules (T = 2000, 4 seeds)."""
    fig = plt.figure(figsize=(W, 3.6), layout='constrained')
    gs = fig.add_gridspec(2, 3, height_ratios=[1.35, 1])
    r = DIV.run(600, seed=7, rule='SR')
    L0 = lengths(r)[:5]
    j = int(np.argmax(L0 * (np.abs(0.5 * (r['A'][:5] + r['B'][:5]) - 0.5).max(1) < 0.3)))  # long and central
    for i, n in enumerate((30, 120, 600)):
        a = fig.add_subplot(gs[0, i])
        rr = dict(A=r['A'][:n], B=r['B'][:n], hostA=r['hostA'][:n], hostB=r['hostB'][:n])
        draw_division(a, rr, color='#9a9a96', w0=1.0, w1=0.2)
        A, B = r['A'][j], r['B'][j]
        d = B - A
        ss = sorted([0.0, 1.0] + [((P - A) @ d) / (d @ d) for t in range(n)
                                  for hh, P in ((rr['hostA'][t], rr['A'][t]), (rr['hostB'][t], rr['B'][t])) if hh == j])
        for k in range(len(ss) - 1):
            p0 = A + ss[k] * d; p1 = A + ss[k + 1] * d
            a.plot([p0[0], p1[0]], [p0[1], p1[1]], color=C[1] if k % 2 else C[0], lw=2.4, solid_capstyle='butt', zorder=5)
        a.set_title(f'$T={n}$: {len(ss) - 1} spans', fontsize=8, pad=2)
        panel(a, 'ABC'[i], x=0.0)
    d = fig.add_subplot(gs[1, :])
    T = 2000; lst = {}
    for nm in ('SR', 'uniform', 'rect', 'centroid', 'balanced', 'regular'):
        S = []
        for s in range(4):
            sp, _ = spans(DIV.run(T, seed=s, rule=nm)); S.append(sp * np.sqrt(T))
        S = np.concatenate(S)
        lst[nm] = ((S ** 11).sum() / S.sum()) ** 0.1
        xs = np.sort(S); cw = 1 - np.r_[0, np.cumsum(xs)[:-1]] / xs.sum()     # length-weighted tail
        col, mk = RULE[nm]
        grid = np.logspace(-1.9, np.log10(xs.max()), 34)
        cg = np.interp(grid, xs, cw)
        d.loglog(grid, cg, marker=mk, color=col, ms=3, lw=0.9, label=f'{nm} ($\\ell_*\\sqrt{{T}}={lst[nm]:.1f}$)')
    d.set_xlabel(r'span length $\ell\,T^{1/2}$'); d.set_ylabel(r'share of length in spans $\geq\ell$')
    d.set_ylim(1e-4, 1.5); d.set_xlim(0.012, 60)
    d.legend(loc='lower left', ncol=2, fontsize=6.5); panel(d, 'D', x=-0.07)
    print('ch05_spans: l_* sqrt(T) at T=2000:', {k: round(v, 2) for k, v in lst.items()})
    return save(fig, 'ch05_spans')


# ----------------------------------------------------------------------------------------- Ch. 6
def qrule(name):
    PL = 1.3247179572447460; T31 = 1.4655712318767680
    return {
        'periodic': ('largest', 0.5, 'perp'),
        'golden': ('largest', TAU ** -2, 'perp'),
        'golden-anti': ('largest', ('avoid', TAU ** -2, 'low'), 'perp'),
        'golden-random': ('largest', ('side', TAU ** -2), 'perp'),
        'plastic': ('largest', PL ** -3, 'perp'),
        '(3,1)': ('largest', T31 ** -3, 'perp'),
        'r=0.3': ('largest', 0.3, 'perp'),
        'uniform split': ('largest', 'uniform', 'perp'),
    }[name]


def ch06_divisions():
    """Eight fixed-ratio and random divisions of the square after T = 233 cuts."""
    names = ['periodic', 'golden', 'golden-anti', 'golden-random', 'plastic', '(3,1)', 'r=0.3', 'uniform split']
    titles = [r'$r_0=1/2$', r'golden, aligned', r'golden, anti-aligned', r'golden, random side',
              r'plastic, aligned', r'$(3,1)$, aligned', r'$r_0=0.3$, aligned', r'uniform split']
    fig, axs = figure(2, 4, 2.65)
    for i, (nm, tl) in enumerate(zip(names, titles)):
        a = axs.flat[i]
        r = QD.run(233, rule=qrule(nm), seed=1)
        draw_division(a, r, w0=1.2, w1=0.3)
        a.set_title(tl, fontsize=7.5, pad=2)
        panel(a, 'ABCDEFGH'[i], x=-0.02)
    return save(fig, 'ch06_divisions')


def shapes_of(r, tol=1e-6):
    wh = r['leaf_wh']
    asp = np.maximum(wh[:, 0], wh[:, 1]) / np.minimum(wh[:, 0], wh[:, 1])
    area = wh[:, 0] * wh[:, 1]
    keys = {}
    for a_, A_ in zip(asp, area):
        k = round(a_, 5)
        keys.setdefault(k, []).append(A_)
    return {k: (np.mean(v), len(v)) for k, v in sorted(keys.items())}


def ch06_shapes():
    """Cell shapes up to similarity after T = 2000 cuts, drawn with equal short sides; the number
    above each rectangle is its share of the cells, the number inside its aspect ratio."""
    cases = [('periodic', r'$r_0=1/2$'), ('golden', r'golden, $r_0=\tau^{-2}$'), ('plastic', r'plastic, $r_0=\rho^{-3}$'),
             ('(3,1)', r'$(3,1)$, $r_0=\theta^{-3}$')]
    fig, a = plt.subplots(figsize=(W, 2.2))
    fig.subplots_adjust(0.01, 0.01, 0.99, 0.99)
    sside = 0.36; dy = 0.58
    for row, (nm, tl) in enumerate(cases):
        y = (len(cases) - 1 - row) * dy
        r = QD.run(2000, rule=qrule(nm), seed=0)
        sh = shapes_of(r); N = sum(v[1] for v in sh.values())
        a.text(0.0, y + sside / 2, f'{tl}\n{len(sh)} shapes', va='center', fontsize=7.5)
        x = 1.25
        for asp, (Am, cnt) in sh.items():
            w = sside * asp
            a.add_patch(Rectangle((x, y), w, sside, fc=LIGHT, ec=INK, lw=0.7))
            a.text(x + w / 2, y + sside / 2, f'{asp:.3g}', ha='center', va='center', fontsize=6.5)
            a.text(x + w / 2, y + sside + 0.04, f'{cnt / N:.2f}', ha='center', va='bottom', fontsize=6.5, color=MUTED)
            x += w + 0.14
        print('ch06_shapes', nm, len(sh), {round(k, 4): v[1] for k, v in sh.items()})
    a.set_xlim(-0.02, 4.6); a.set_ylim(-0.05, (len(cases) - 1) * dy + sside + 0.2)
    schematic(a)
    return save(fig, 'ch06_shapes')


def ch06_bragg():
    """A: brightest-peak weight of 1D split sequences against N; B: of 2D junction sets against T."""
    fig, (a, b) = figure(1, 2, 3.15)
    od = json.load(open(os.path.join(CR, 'oned.json')))
    S1 = [('(2,1)', 'golden', 0), ('(3,1)', '(3,1)', 1), ('(4,1)', '(4,1)', 2), ('(5,1)', '(5,1)', 3), ('(3,2)', 'plastic', 4)]
    for nm, lab, i in S1:
        d = [o for o in od if o['case'] == nm]
        a.loglog([o['N'] for o in d], [o['Imax'] for o in d], marker=MARK[i], color=C[i], ms=3, ls=LS[0], lw=0.9, label=lab)
    for nm in ('(4,3)', '(5,3)'):
        d = [o for o in od if o['case'] == nm]
        a.loglog([o['N'] for o in d], [o['Imax'] for o in d], marker='x', color=MUTED, ms=3, ls=':', lw=0.9,
                 label='not Pisot' if nm == '(4,3)' else None)
    d = [o for o in od if o['case'] == 'r=0.3']
    a.loglog([o['N'] for o in d], [o['Imax'] for o in d], marker='v', color=C[5], ms=3, ls='--', lw=0.9, label=r'$r_0=0.3$')
    Nn = np.array([1e3, 3e6]); a.loglog(Nn, 2.0 / Nn, color=INK, lw=0.6)
    a.text(1.6e3, 4e-6, r'$\propto N^{-1}$', fontsize=8)
    a.set_xlabel('$N$ points'); a.set_ylabel(r'$I_{\max}$, one dimension'); panel(a, 'A')
    a.legend(loc='upper center', bbox_to_anchor=(0.45, -0.22), fontsize=6.5, ncol=2)
    b2 = json.load(open(os.path.join(CR, 'bragg2.json')))
    S2 = [('golden', 'golden, aligned', C[0], 'o', '-', True), ('golden-avoid', 'golden, anti-aligned', C[0], 'o', '--', False),
          ('golden-side', 'golden, random side', C[1], 's', '-.', True),
          ('(3,2)', 'plastic, aligned', C[4], 'D', '-', True), ('(3,2)-avoid', 'plastic, anti-aligned', C[4], 'D', '--', False),
          ('r0.3', r'$r_0=0.3$', C[5], 'v', '--', True), ('uniform', 'uniform split', MUTED, 'x', ':', True)]
    for nm, lab, col, mk, ls, filled in S2:
        d = sorted([o for o in b2 if o['rule'] == nm], key=lambda o: o['T'])
        if d:
            b.loglog([o['T'] for o in d], [o['Imax'] for o in d], marker=mk, color=col, ls=ls, lw=0.9, ms=3.2,
                     mfc=col if filled else 'white', label=lab)
    Tt = np.array([3e3, 1.5e6]); b.loglog(Tt, 6.0 / Tt, color=INK, lw=0.6); b.text(4.5e3, 1.5e-5, r'$\propto T^{-1}$', fontsize=8)
    b.set_xlabel('$T$ cuts'); b.set_ylabel(r'$I_{\max}$, along an axis'); panel(b, 'B')
    b.legend(loc='upper center', bbox_to_anchor=(0.45, -0.22), fontsize=6.5, ncol=2)
    return save(fig, 'ch06_bragg')


def kakutani_1d(N, r0):
    """Largest-first splitting of [0,1] at ratio r0 (low side), returning the N-1 interior points."""
    import heapq
    h = [(-1.0, 0.0)]; pts = []
    for _ in range(N - 1):
        L, x = heapq.heappop(h); L = -L
        y = x + r0 * L; pts.append(y)
        heapq.heappush(h, (-(r0 * L), x)); heapq.heappush(h, (-((1 - r0) * L), y))
    return np.array(pts)


def ch06_sq():
    """Structure factor S(q) of 1D split sequences: golden (Pisot) against r0 = 0.3."""
    fig, axs = figure(1, 2, 1.8, sharey=True)
    N = 4096
    q = np.linspace(0.05, 2.0, 6000) * 2 * np.pi * N
    for a, (r0, lab, col, l) in zip(axs, [(TAU ** -2, r'golden, $r_0=\tau^{-2}$', C[0], 'A'),
                                        (0.3, r'$r_0=0.3$', C[5], 'B')]):
        x = kakutani_1d(N, r0)
        Sq = np.abs(np.exp(1j * np.outer(q, x)).sum(1)) ** 2 / N
        a.plot(q / (2 * np.pi * N), Sq / N, color=col, lw=0.5)
        a.set_xlabel(r'$q/(2\pi N)$'); a.set_title(lab, fontsize=8, pad=2); panel(a, l)
        print('ch06_sq', lab, 'max S/N =', round((Sq / N).max(), 3))
    axs[0].set_ylabel(r'$S(q)/N$')
    return save(fig, 'ch06_sq')


def ring_points(p, q, N):
    """1D largest-first splitting with r0 = theta^-p, 1 - r0 = theta^-q, kept exactly in Z[theta].
    Elements are integer vectors in the basis 1, theta, ..., theta^(p-1); theta^p = theta^(p-q) + 1."""
    import heapq
    # multiplication by theta^{-1}: theta^{-1} = theta^{p-1} - theta^{p-q-1}
    M = np.zeros((p, p), dtype=object)
    for k in range(p):
        # theta^{-1} * theta^k
        if k >= 1:
            M[k - 1, k] = 1
        else:
            M[p - 1, 0] += 1
            if p - q - 1 >= 0:
                M[p - q - 1, 0] -= 1
    def mul_inv(v, n):
        for _ in range(n):
            v = M.dot(v)
        return v
    co = np.zeros(p + 1); co[0] = 1; co[q] -= 1; co[p] -= 1     # x^p - x^(p-q) - 1
    roots = np.roots(co)
    theta = max(roots, key=lambda z: abs(z)).real
    conj = [z for z in roots if abs(z - theta) > 1e-9]
    zc = max(conj, key=lambda z: abs(z))
    def val(v, z):
        return sum(complex(int(v[k])) * z ** k for k in range(p))
    one = np.array([1] + [0] * (p - 1), dtype=object)
    zero = np.zeros(p, dtype=object)
    h = [(-1.0, 0, one.copy(), zero.copy())]; cnt = 1; pts = []
    for _ in range(N - 1):
        Lf, _, L, x = heapq.heappop(h)
        Llow = mul_inv(L, p); Lhigh = mul_inv(L, q)
        y = x + Llow
        pts.append(y)
        heapq.heappush(h, (Lf * theta ** -p, cnt, Llow, x)); cnt += 1
        heapq.heappush(h, (Lf * theta ** -q, cnt, Lhigh, y)); cnt += 1
    X = np.array([val(v, theta).real for v in pts]); Xc = np.array([val(v, zc) for v in pts])
    return theta, abs(zc), X, Xc


def shadows(p, q, N):
    """Shadow coordinates in units of the smallest interval: x' * theta'^K with theta^-K = l_min."""
    th, zabs, X, Xc = ring_points(p, q, N)
    co = np.zeros(p + 1); co[0] = 1; co[q] -= 1; co[p] -= 1
    roots = np.roots(co); conj = [z for z in roots if abs(z - th) > 1e-9]; zc = max(conj, key=lambda z: abs(z))
    gaps = np.diff(np.sort(np.r_[0, X, 1])); K = int(round(math.log(1 / gaps.min()) / math.log(th)))
    return th, zabs, X, Xc * zc ** K


def ch06_shadow():
    """A: junctions of the 1D golden split and their shadows (conjugate images) in units of the
    smallest interval. B: spread of the shadows against N: bounded for Pisot splits, growing otherwise."""
    fig, (a, b) = figure(1, 2, 2.6)
    th, zabs, X, Y = shadows(2, 1, 1500)
    a.plot(X, Y.real, '.', color=C[0], ms=1.6)
    a.set_xlabel(r'junction coordinate $x$'); a.set_ylabel(r"shadow $x^\prime$ (smallest-interval units)")
    a.set_title('golden split, $N=1500$', fontsize=8, pad=2); panel(a, 'A')
    cases = [(2, 1, 'golden (Pisot)', 0), (3, 2, 'plastic (Pisot)', 4), (4, 3, '(4,3), not Pisot', 1), (5, 3, '(5,3), not Pisot', 3)]
    Ns = [100, 200, 400, 800, 1600, 3200]
    for p_, q_, lab, i in cases:
        spr = []
        for N in Ns:
            _, _, _, Y = shadows(p_, q_, N)
            spr.append(np.abs(Y).max())
        b.loglog(Ns, spr, marker=MARK[i], color=C[i], ls=LS[i], lw=0.9, ms=3.2, label=lab)
        print('ch06_shadow', lab, 'max|shadow| vs N:', np.round(spr, 2))
    b.set_xlabel('$N$ points'); b.set_ylabel(r"largest $|x'|$"); b.set_ylim(0.5, 400)
    b.legend(loc='center right', bbox_to_anchor=(1.0, 0.42), ncol=1, fontsize=6); panel(b, 'B')
    return save(fig, 'ch06_shadow')


# ----------------------------------------------------------------------------------------- Ch. 7
def spanning_lines(r, tol=1e-9):
    """Straight lines spanning the unit square (frame excluded): union of collinear cuts covers [0,1]."""
    A, B = r['A'], r['B']; out = []
    for ax_ in (0, 1):                      # 0: vertical lines (x const), 1: horizontal (y const)
        groups = {}
        for t in range(len(A)):
            if abs(A[t, ax_] - B[t, ax_]) < tol:
                key = round(A[t, ax_], 9)
                o = 1 - ax_
                groups.setdefault(key, []).append(tuple(sorted((A[t, o], B[t, o]))))
        for key, iv in groups.items():
            iv.sort(); cur = 0.0; ok = True
            for lo, hi in iv:
                if lo > cur + 1e-9:
                    ok = False; break
                cur = max(cur, hi)
            if ok and cur >= 1 - 1e-9:
                out.append((ax_, key))
    return out


def ch07_lines():
    """Golden divisions after T = 610 cuts with spanning lines highlighted: aligned against anti-aligned."""
    fig, axs = figure(1, 2, 2.45)
    for a, (nm, tl, l) in zip(axs, [('golden', 'golden, aligned', 'A'), ('golden-anti', 'golden, anti-aligned', 'B')]):
        r = QD.run(610, rule=qrule(nm), seed=0)
        draw_division(a, r, color='#8c8c88', w0=0.9, w1=0.25)
        sl = spanning_lines(r)
        for ax_, key in sl:
            if ax_ == 0:
                a.plot([key, key], [0, 1], color=C[1], lw=1.0, zorder=5)
            else:
                a.plot([0, 1], [key, key], color=C[1], lw=1.0, zorder=5)
        a.set_title(f'{tl}: $m={len(sl)}$', fontsize=8, pad=2); panel(a, l, x=-0.02)
        print('ch07_lines', nm, 'm =', len(sl))
    return save(fig, 'ch07_lines')


def ch07_crossing():
    """Schematic: a cut end that lands on an existing junction across the host (X-crossing) and one
    that does not (two T junctions); the anti-aligned rule picks the candidate with fewer crossings."""
    fig, axs = figure(1, 3, 1.55)
    for a in axs:
        schematic(a); a.set_xlim(-0.05, 1.05); a.set_ylim(-0.05, 1.05)
    # A: the host and a stem from below
    for a, xs, tl in [(axs[0], 0.4, 'a stem on the host'), (axs[1], 0.4, 'X-crossing'), (axs[2], 0.62, 'two T junctions')]:
        a.plot([0, 1], [0.5, 0.5], color=INK, lw=2.2)                 # host
        a.plot([0.4, 0.4], [0.0, 0.5], color=INK, lw=1.2)               # existing stem below
        a.set_title(tl, fontsize=8, pad=2)
    axs[1].plot([0.4, 0.4], [0.5, 1.0], color=C[1], lw=1.4)
    axs[2].plot([0.62, 0.62], [0.5, 1.0], color=C[1], lw=1.4)
    axs[2].plot([0.4, 0.4], [0.5, 1.0], color=C[1], lw=0.8, ls=':')
    axs[2].annotate('', xy=(0.6, 0.85), xytext=(0.42, 0.85), arrowprops=dict(arrowstyle='->', lw=0.6, color=MUTED))
    axs[0].text(0.43, 0.2, 'stem', fontsize=7); axs[0].text(0.75, 0.55, 'host', fontsize=7)
    axs[1].text(0.43, 0.8, 'new cut', fontsize=7, color=C[1])
    axs[2].text(0.65, 0.8, 'new cut', fontsize=7, color=C[1])
    for i, a in enumerate(axs):
        panel(a, 'ABC'[i], x=-0.02)
    return save(fig, 'ch07_crossing')


def ch07_mech():
    """A: spanning lines m against T with the bounds of Theorem 7.3 (golden);
    B: largest index from the pinned stiffness, and rigid-joint index; C: stretching share."""
    fig, axs = figure(1, 3, 2.3)
    a, b, c = axs
    ce = json.load(open(os.path.join(CR, 'ceiling.json')))
    SC = [('golden', 'golden, aligned', C[0], 'o', '-', True), ('r0.3', r'$r_0=0.3$, aligned', C[5], 'v', '--', True),
          ('golden-side', 'golden, random side', C[1], 's', '-.', True),
          ('golden-avoid', 'golden, anti-aligned', C[0], 'o', '--', False),
          ('plastic51-avoid', '(5,1), anti-aligned', C[3], 'D', '--', False), ('uniform', 'uniform split', MUTED, 'x', ':', True)]
    for nm, lab, col, mk, ls, filled in SC:
        Ts = sorted(set(o['T'] for o in ce if o['rule'] == nm))
        m = [np.mean([o['m'] for o in ce if o['rule'] == nm and o['T'] == T]) for T in Ts]
        nx = [np.mean([o['nmax_x'] for o in ce if o['rule'] == nm and o['T'] == T]) for T in Ts]
        kw = dict(marker=mk, color=col, ls=ls, lw=0.9, ms=3, mfc=col if filled else 'white')
        a.plot(Ts, np.maximum(m, 0.7), label=lab, **kw); b.plot(Ts, nx, **kw)
    Tg = np.logspace(2.5, 6.2, 20); rmin = TAU ** -2
    a.fill_between(Tg, 2 * (rmin * np.sqrt(Tg + 1) - 1), 2 * (np.sqrt(Tg + 1) / rmin - 1), color=LIGHT, lw=0, zorder=0)
    a.text(2e3, 3e3, 'bounds,\ngolden', fontsize=6.5, color=MUTED)
    a.set_xscale('log'); a.set_yscale('log'); a.set_xlabel('$T$'); a.set_ylabel('spanning lines $m$'); panel(a, 'A')
    b.plot(Tg, 1.45 * Tg ** 0.25, color=INK, lw=0.6); b.text(3e3, 16, r'$T^{1/4}$', fontsize=8)
    m3 = json.load(open(os.path.join(CR, 'mech3.json')))

    def m3get(nm, rho, key):
        Ts = sorted(set(o['T'] for o in m3 if o['rule'] == nm))
        return Ts, [np.mean([o[key] for o in m3 if o['rule'] == nm and o['T'] == T and o['rho_t'] == rho and o['model'] == 'EB'])
                    for T in Ts]
    for nm, col, filled in (('golden', C[0], True), ('golden-avoid', C[0], False), ('uniform', MUTED, True)):
        Ts, nx = m3get(nm, 0.1, 'n_x')
        b.plot(Ts, nx, ls='none', marker='*', ms=5, color=col, mfc=col if filled else 'white')
    b.set_xscale('log'); b.set_yscale('log'); b.set_xlabel('$T$'); b.set_ylabel(r'index ceiling $n_{\max,x}$')
    from matplotlib.ticker import FixedLocator, NullLocator, ScalarFormatter
    b.yaxis.set_major_locator(FixedLocator([1, 2, 5, 10, 20, 50])); b.yaxis.set_minor_locator(NullLocator())
    b.yaxis.set_major_formatter(ScalarFormatter()); panel(b, 'B')
    M3 = [('golden', C[0], 'o', True), ('golden-avoid', C[0], 'o', False), ('(5,1)-avoid', C[3], 'D', False),
          ('(3,2)-avoid', C[4], 'D', False), ('uniform', MUTED, 'x', True)]
    for nm, col, mk, filled in M3:
        for rho in (0.05, 0.1, 0.2):
            Ts, s = m3get(nm, rho, 'pin_ratio'); s = np.array(s); x = rho ** 2 * np.sqrt(Ts)
            c.plot(x, s / (1 - s), mk, ms=3, color=col, mfc=col if filled else 'white', ls='none')
    xg = np.array([0.02, 6]); c.plot(xg, 0.17 / xg, color=INK, lw=0.6); c.text(0.03, 0.06, r'$\propto x^{-1}$', fontsize=8)
    c.set_xscale('log'); c.set_yscale('log'); c.set_xlabel(r'$x=\bar\rho^{2}T^{1/2}$'); c.set_ylabel(r'$s/(1-s)$'); panel(c, 'C')
    h, l = a.get_legend_handles_labels()
    from matplotlib.lines import Line2D
    h += [Line2D([], [], color=C[4], ls='none', marker='D', ms=3, mfc='white'),
          Line2D([], [], color=INK, ls='none', marker='*', ms=5)]
    l += ['plastic, anti-aligned', r'rigid joints, $\bar\rho=0.1$']
    fig.legend(h, l, loc='outside lower center', ncol=3, fontsize=6.5)
    return save(fig, 'ch07_mech')


def ch07_classes():
    """Order and alignment classes as a 2 x 2 table of thumbnails (T = 89 cuts)."""
    fig = plt.figure(figsize=(W, 2.7))
    cells = {(0, 0): [('periodic', r'$r_0=1/2$'), ('golden', 'golden')],
             (0, 1): [('golden-anti', 'golden, anti-aligned'), ('golden-random', 'golden, random side*')],
             (1, 0): [('r=0.3', r'$r_0=0.3$')],
             (1, 1): [('uniform split', 'uniform split'), ('SR', 'SR')]}
    s = 0.19; x0 = [0.075, 0.075 + s + 0.015, 0.545, 0.545 + s + 0.015]; y0 = [0.53, 0.05]
    hgt = s * W / 2.7
    for (i, jj), items in cells.items():
        for k, (nm, tl) in enumerate(items):
            a = fig.add_axes([x0[2 * jj + k], y0[i], s, hgt])
            r = DIV.run(89, seed=3, rule='SR') if nm == 'SR' else QD.run(89, rule=qrule(nm), seed=2)
            draw_division(a, r, w0=1.1, w1=0.3)
            a.set_title(tl, fontsize=7, pad=2)
    fig.text(0.02, y0[0] + hgt / 2, 'ordered\n(Bragg peaks)', rotation=90, ha='center', va='center', fontsize=8)
    fig.text(0.02, y0[1] + hgt / 2, 'disordered', rotation=90, ha='center', va='center', fontsize=8)
    fig.text(0.27, 0.975, r'aligned, $\mu=1/2$: stretch dominated', ha='center', va='top', fontsize=8)
    fig.text(0.74, 0.975, r'non-aligned, $\mu=0$: bending dominated', ha='center', va='top', fontsize=8)
    fig.add_artist(plt.Line2D([0.522, 0.522], [0.02, 0.93], color=MUTED, lw=0.6))
    fig.add_artist(plt.Line2D([0.06, 0.98], [0.49, 0.49], color=MUTED, lw=0.6))
    return save(fig, 'ch07_classes')


# ----------------------------------------------------------------------------------------- Ch. 8
def ch08_snapshots():
    """Parallel growth with N = 300 walls at Pi = 1e-2, 1e2 and 1e6; line width by nucleation rank."""
    import pargrow as PG
    fig, axs = figure(1, 3, 1.75)
    for a, (Pi, l) in zip(axs, [(1e-2, 'A'), (1e4, 'B'), (1e6, 'C')]):
        r = PG.run(300, Pi, seed=2)
        P, D = r['P'], r['D']; n = len(P)
        order = np.argsort(r['t0'])
        rank = np.empty(n, int); rank[order] = np.arange(n)
        segs = [(P[i] - r['sm'][i] * D[i], P[i] + r['sp'][i] * D[i]) for i in range(n)]   # sm: extent along -D
        lw = [0.3 + 1.3 * (1 - rank[i] / n) ** 2 for i in range(n)]
        a.add_collection(LineCollection(segs, colors=INK, linewidths=lw))
        frame(a)
        a.set_title(rf'$\Pi=10^{{{int(round(math.log10(Pi)))}}}$', fontsize=8, pad=2); panel(a, l, x=-0.02)
    return save(fig, 'ch08_snapshots')


def ch08_scan():
    """A: contact exponent against Pi. B: mean clustering against Pi. C: crossover rank.
    D: cohort mean degree relative to sequential division (bio/results)."""
    import glob
    fig, axs = figure(2, 2, 3.6)
    sc = json.load(open(os.path.join(BR, 'scan_N20000.json')))
    Pis = sorted(sc, key=float); x = np.array([float(p) for p in Pis])
    g10 = np.array([np.mean([o['gamma10'] for o in sc[p]]) for p in Pis])
    g6 = np.array([np.mean([o['gamma6'] for o in sc[p]]) for p in Pis])
    Cm = np.array([np.mean([o['C'] for o in sc[p]]) for p in Pis])
    a = axs[0, 0]
    a.semilogx(x, g10, 'o-', color=C[0], label=r'fit $k\geq10$'); a.semilogx(x, g6, 's--', color=C[1], label=r'fit $k\geq6$')
    a.axhline(3, color=MUTED, lw=0.6, ls=':'); a.set_ylim(2.5, 10)
    a.set_xlabel(r'$\Pi$'); a.set_ylabel(r'contact exponent $\gamma$'); a.legend(loc='upper left'); panel(a, 'A')
    b = axs[0, 1]
    b.semilogx(x, Cm, 'o-', color=C[2]); b.set_ylim(0, 0.45)
    b.set_xlabel(r'$\Pi$'); b.set_ylabel(r'mean clustering $\langle C\rangle$'); panel(b, 'B')
    N = 20000; edges = np.unique(np.logspace(0, np.log10(N), 30).astype(int)); cen = np.sqrt(edges[:-1] * edges[1:])

    def cohort(P):
        ks = np.mean([np.load(f) for f in sorted(glob.glob(f'{BR}/k_N{N}_Pi{P}_s*.npy'))], 0)
        return np.array([ks[lo:hi].mean() for lo, hi in zip(edges[:-1], edges[1:])])
    ref = cohort('0.001'); ns = []
    d = axs[1, 1]
    for i, P in enumerate(['1000', '10000', '1e+06']):
        rr = cohort(P) / ref
        d.semilogx(cen, rr, marker=MARK[i], ms=2.8, color=C[i], ls=LS[i], lw=0.9,
                   label=rf'$\Pi=10^{{{int(round(math.log10(float(P))))}}}$')
        j = np.where(rr >= 0.5)[0]; ns.append((float(P), cen[j[0]]))
    d.axhline(0.5, color=MUTED, lw=0.6, ls=':'); d.set_ylim(0, 1.6)
    d.set_xlabel('birth rank $i$'); d.set_ylabel(r'$\bar k(i)/\bar k_{\Pi\to0}(i)$'); d.legend(loc='lower right'); panel(d, 'D')
    ns = np.array(ns)
    c = axs[1, 0]
    c.loglog(ns[:, 0], ns[:, 1], 'o', color=C[0], ms=4, label='simulation')
    xx = np.logspace(2.7, 6.3, 10); c.loglog(xx, 0.04 * xx ** (2 / 3), color=INK, lw=0.8, label=r'$0.04\,\Pi^{2/3}$')
    c.set_xlabel(r'$\Pi$'); c.set_ylabel(r'crossover rank $n^*$'); c.legend(loc='upper left'); panel(c, 'C')
    print('ch08_scan n*/Pi^(2/3):', np.round(ns[:, 1] / ns[:, 0] ** (2 / 3), 3))
    return save(fig, 'ch08_scan')


def ch08_turnover():
    """A: schematic of a tip that stops, its host removed, and the tip regrowing.
    B: contact distributions in the steady state with turnover (bio/results) against no turnover."""
    import pargrow as PG
    fig = plt.figure(figsize=(W, 1.95), layout='constrained')
    gs = fig.add_gridspec(1, 4, width_ratios=[0.7, 0.7, 0.7, 1.6])
    for i, tl in enumerate(['stops on a wall', 'wall removed', 'grows again']):
        a = fig.add_subplot(gs[i]); schematic(a); a.set_xlim(-0.05, 1.05); a.set_ylim(-0.05, 1.05)
        a.plot([0, 1], [0, 0], color=INK, lw=2); a.plot([0, 1], [1, 1], color=INK, lw=2)
        if i < 2:
            a.plot([0.0, 1.0], [0.6, 0.6], color=INK if i == 0 else LIGHT, lw=1.4, ls='-' if i == 0 else '--')
        top = 0.6 if i < 2 else 1.0
        a.plot([0.5, 0.5], [0.0, top], color=C[1], lw=1.4)
        if i == 2:
            a.annotate('', xy=(0.5, 0.97), xytext=(0.5, 0.7), arrowprops=dict(arrowstyle='->', color=C[1], lw=0.8))
        a.set_title(tl, fontsize=7, pad=2)
        if i == 0:
            panel(a, 'A', x=-0.1, y=1.12)
    b = fig.add_subplot(gs[3])
    q = [2, 4, 8, 16, 32, 64]
    sr = np.mean([[(np.bincount(r['E'].ravel(), minlength=1500) >= v).mean() for v in q]
                  for r in (PG.run(1500, 1e-3, seed=s) for s in range(4))], 0)
    b.loglog(q, sr, color=INK, lw=1.0, marker='o', ms=3, label='no turnover')
    for s, i in ((0, 1), (1, 0), (2, 2)):
        t = json.load(open(os.path.join(BR, f'turnover_nss1500_stab{s}.json')))['0.01']
        cc = np.mean([[v for _, v in o['ccdf']] for o in t], 0); qq = [k for k, _ in t[0]['ccdf']]
        m = cc > 0
        b.loglog(np.array(qq)[m], cc[m], marker=MARK[i + 1], ls=LS[i + 1], color=C[i], ms=3, lw=0.9,
                 label=('uniform removal' if s == 0 else f'removal $\\propto(2/k)^{s}$'))
    b.set_xticks(q); b.set_xticklabels([str(v) for v in q]); b.minorticks_off()
    b.set_xlabel('$k$'); b.set_ylabel(r'$P(K\geq k)$'); b.legend(loc='lower left', fontsize=6.3); panel(b, 'B')
    return save(fig, 'ch08_turnover')


FIGS_ALL = ['ch05_births', 'ch05_hostage', 'ch05_spans', 'ch06_divisions', 'ch06_shapes', 'ch06_bragg', 'ch06_sq',
            'ch06_shadow', 'ch07_lines', 'ch07_crossing', 'ch07_mech', 'ch07_classes', 'ch08_snapshots', 'ch08_scan',
            'ch08_turnover']

if __name__ == '__main__':
    for nm in (sys.argv[1:] or FIGS_ALL):
        print(nm, '->', globals()[nm]())
