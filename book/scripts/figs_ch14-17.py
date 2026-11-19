"""Figures for Part III (Chapters 14-17) at book measure.

    ~/av2atg/scalerich/bio/.venv/bin/python figs_ch14-17.py [name ...]   (no name: all)

Data are read from the repository results (beyond/results, classes/results); the few new
computations (floppy modes of small pin-jointed frames, spin-wave modes at small T, the
divisions drawn in the schematics) run in seconds and are labelled in the captions.
"""
import os, sys, json, math
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from bookstyle import *                     # noqa: F401,F403
import matplotlib
import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle, Polygon, FancyArrowPatch, Circle

BEY = os.path.join(REPO, 'beyond'); CLA = os.path.join(REPO, 'classes'); RG = os.path.join(REPO, 'rg')
for p in (BEY, CLA, RG):
    if p not in sys.path:
        sys.path.insert(0, p)
RB = os.path.join(BEY, 'results'); RC = os.path.join(CLA, 'results')
RULES = ['SR', 'uniform', 'rect', 'centroid', 'balanced', 'regular']
FRAME_RULES = ['SR', 'rect', 'centroid', 'balanced', 'regular']


def jl(*p):
    return json.load(open(os.path.join(*p)))


def sty(r, **kw):
    c, m = RULE[r]
    d = dict(color=c, marker=m, ms=3.6, mec=c, mfc=c, lw=1.0, ls='-')
    d.update(kw)
    return d


def sct(r, s=9):
    c, m = RULE[r]
    return dict(marker=m, s=s, edgecolors=c, facecolors=c, linewidths=0.5, alpha=0.85)


def rule_legend(fig, rules, extra=(), ncol=6, y=1.0):
    h = [Line2D([], [], **sty(r)) for r in rules] + [e[0] for e in extra]
    l = list(rules) + [e[1] for e in extra]
    fig.legend(h, l, loc='outside upper center', ncol=ncol, frameon=False,
               handlelength=1.8, columnspacing=1.0, handletextpad=0.4)


def logx(ax, ticks):
    ax.set_xscale('log'); ax.set_xticks(ticks); ax.set_xticklabels(['%g' % t for t in ticks])
    ax.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())


def gm(v):
    return float(np.exp(np.mean(np.log(v))))


def draw_division(ax, A, B, lw=None, frame=True, color=INK, w0=1.4, w1=0.25, alpha=0.5):
    """walls in birth order; width ~ t^-alpha (alpha=0.5 default), frame drawn thick"""
    T = len(A)
    if lw is None:
        t = np.arange(1, T + 1)
        lw = w1 + (w0 - w1) * t ** (-alpha)
    ax.add_collection(LineCollection(np.stack([A, B], 1), linewidths=lw, colors=color,
                                     capstyle='butt'))
    if frame:
        ax.plot([0, 1, 1, 0, 0], [0, 0, 1, 1, 0], color=color, lw=w0 + 0.2, solid_joinstyle='miter')
    ax.set_xlim(-0.02, 1.02); ax.set_ylim(-0.02, 1.02); schematic(ax)


# =============================================================================== Chapter 14
def ch14_maxwell():
    """pin-jointed frames of SR divisions: floppy-mode count = T + 1 exactly, and one mode drawn"""
    import divisions, srtree
    from scipy.linalg import null_space
    rows = []
    for T in (4, 8, 16, 32, 64, 128):
        for seed in range(3):
            g = divisions.run(T, seed, 'SR')
            X, S = srtree.network(g, frame=True)[:2]
            d = X[S[:, 1]] - X[S[:, 0]]; e = d / np.linalg.norm(d, axis=1)[:, None]
            R = np.zeros((len(S), 2 * len(X)))
            for b, (i, j) in enumerate(S):
                R[b, 2 * i:2 * i + 2] = -e[b]; R[b, 2 * j:2 * j + 2] = e[b]
            rank = np.linalg.matrix_rank(R, tol=1e-9)
            rows.append((T, seed, len(X), len(S), 2 * len(X) - rank - 3))
    # one mode on a small division
    T = 7; g = divisions.run(T, 5, 'SR')
    X, S = srtree.network(g, frame=True)[:2]
    d = X[S[:, 1]] - X[S[:, 0]]; e = d / np.linalg.norm(d, axis=1)[:, None]
    R = np.zeros((len(S), 2 * len(X)))
    for b, (i, j) in enumerate(S):
        R[b, 2 * i:2 * i + 2] = -e[b]; R[b, 2 * j:2 * j + 2] = e[b]
    N = null_space(R, rcond=1e-9)
    # remove rigid motions (two translations, one rotation about the centre)
    rig = np.zeros((2 * len(X), 3)); rig[0::2, 0] = 1; rig[1::2, 1] = 1
    rig[0::2, 2] = -(X[:, 1] - 0.5); rig[1::2, 2] = X[:, 0] - 0.5
    Q, _ = np.linalg.qr(rig)
    Nf = N - Q @ (Q.T @ N)
    # mode that moves the junctions of the last (youngest) wall the most
    tgt = np.zeros(2 * len(X))
    last = [k for k in range(len(X)) if np.min(np.linalg.norm(X[k] - g['A'][-1])) < 1e-9 or
            np.min(np.linalg.norm(X[k] - g['B'][-1])) < 1e-9]
    nrm = np.array([-(g['B'][-1] - g['A'][-1])[1], (g['B'][-1] - g['A'][-1])[0]])
    nrm /= np.linalg.norm(nrm)
    for k in last:
        tgt[2 * k:2 * k + 2] = nrm
    c, *_ = np.linalg.lstsq(Nf, tgt, rcond=None); u = Nf @ c; u /= np.abs(u).max()
    Xd = X + 0.05 * u.reshape(-1, 2)

    fig = plt.figure(figsize=(W, 2.05), layout='constrained')
    gs = fig.add_gridspec(1, 3, width_ratios=[1, 1, 1.25])
    a0 = fig.add_subplot(gs[0]); a1 = fig.add_subplot(gs[1]); a2 = fig.add_subplot(gs[2])
    for ax, XX, col, ttl in ((a0, X, INK, 'frame of spans'), (a1, Xd, C[0], 'a floppy mode')):
        if ax is a1:
            ax.add_collection(LineCollection(X[S], colors=LIGHT, linewidths=1.0))
        ax.add_collection(LineCollection(XX[S], colors=col, linewidths=1.0))
        ax.plot(XX[:, 0], XX[:, 1], 'o', ms=2.2, color=col, mec='white', mew=0.3)
        ax.set_xlim(-0.08, 1.08); ax.set_ylim(-0.08, 1.08); schematic(ax)
        ax.set_title(ttl, fontsize=7.5, pad=2)
    panel(a0, 'A', x=0.0, y=1.06); panel(a1, 'B', x=0.0, y=1.06)
    Ts = sorted({r[0] for r in rows})
    fl = [np.mean([r[4] for r in rows if r[0] == T]) for T in Ts]
    a2.plot(Ts, fl, 'o', color=C[0], ms=4, label='pinned frame')
    tt = np.array([3, 160]); a2.plot(tt, tt + 1, color=MUTED, lw=0.8, ls='--')
    a2.text(9, 32, r'$\Tcuts+1$'.replace(r'\Tcuts', 'T'), color=MUTED, fontsize=7)
    a2.set_xscale('log'); a2.set_yscale('log')
    a2.set_xlabel('cuts $T$'); a2.set_ylabel('floppy modes')
    panel(a2, 'C', x=-0.22)
    out = save(fig, 'ch14_maxwell')
    return out, rows


def _beam(ax, x0, y0, x1, y1, amp, lw=1.4, color=INK, n=60, ends='clamped'):
    """draw a beam from (x0,y0) to (x1,y1) deflected transversely by amp (cubic/clamped shape)"""
    s = np.linspace(0, 1, n)
    shape = (16 * s ** 2 * (1 - s) ** 2) if ends == 'clamped' else np.sin(np.pi * s)
    dx, dy = x1 - x0, y1 - y0; L = math.hypot(dx, dy); nx, ny = -dy / L, dx / L
    ax.plot(x0 + s * dx + amp * shape * nx, y0 + s * dy + amp * shape * ny, color=color, lw=lw,
            solid_capstyle='round')


def ch14_stretchbend():
    """schematic: a triangle stretches its bars, a honeycomb vertex and a T junction bend them"""
    fig, axs = figure(1, 3, 1.75)
    arrow = dict(arrowstyle='-|>', mutation_scale=7, lw=0.8, color=C[1])
    # A: triangle under vertical load: bars shorten, no bending
    a = axs[0]
    P = np.array([[0, 0], [1, 0], [0.5, 0.866]])
    a.add_patch(Polygon(P, closed=True, fill=False, ec=LIGHT, lw=2.2))
    Pd = P.copy(); Pd[2, 1] -= 0.10; Pd[0, 0] -= 0.03; Pd[1, 0] += 0.03
    a.add_patch(Polygon(Pd, closed=True, fill=False, ec=INK, lw=1.3))
    a.add_patch(FancyArrowPatch((0.5, 1.12), (0.5, 0.80), **arrow))
    a.set_title('stretching', fontsize=8, pad=2)
    a.text(0.5, -0.2, 'bars change length', ha='center', fontsize=7, color=MUTED)
    # B: honeycomb vertex: three arms bend
    b = axs[1]
    cen = np.array([0.5, 0.42]); ang = [90, 210, 330]
    for k, th in enumerate(ang):
        t = math.radians(th); q = cen + 0.48 * np.array([math.cos(t), math.sin(t)])
        b.plot([cen[0], q[0]], [cen[1], q[1]], color=LIGHT, lw=2.2)
    for k, th in enumerate(ang):
        t = math.radians(th); q = cen + 0.48 * np.array([math.cos(t), math.sin(t)])
        amp = 0.0 if k == 0 else (0.07 if k == 1 else -0.07)
        _beam(b, cen[0], cen[1] - 0.06, q[0], q[1], amp, ends='pinned')
    b.add_patch(FancyArrowPatch((0.5, 1.12), (0.5, 0.94), **arrow))
    b.set_title('bending (honeycomb)', fontsize=8, pad=2)
    b.text(0.5, -0.2, 'arms bend at the vertex', ha='center', fontsize=7, color=MUTED)
    # C: T junction: the stem pushes, the host bends
    c = axs[2]
    c.plot([0.0, 1.0], [0.25, 0.25], color=LIGHT, lw=2.2); c.plot([0.5, 0.5], [0.25, 0.95], color=LIGHT, lw=2.2)
    _beam(c, 0.0, 0.25, 1.0, 0.25, -0.12, lw=1.6)
    c.plot([0.5, 0.5], [0.25 - 0.12, 0.95 - 0.12], color=INK, lw=1.1)
    for x in (0.0, 1.0):
        c.plot([x, x], [0.16, 0.34], color=INK, lw=2.4)
    c.add_patch(FancyArrowPatch((0.5, 1.12), (0.5, 0.86), **arrow))
    c.set_title('bending (T junction)', fontsize=8, pad=2)
    c.text(0.5, -0.2, 'the host bends under the stem', ha='center', fontsize=7, color=MUTED)
    for ax, s in zip(axs, 'ABC'):
        ax.set_xlim(-0.1, 1.1); ax.set_ylim(-0.28, 1.15); schematic(ax); panel(ax, s, x=0.0, y=1.0)
    return save(fig, 'ch14_stretchbend')


def ch14_tiling():
    """A: the beam element between two junction blocks; B: an SR cell and its 2x2 mirror supercell"""
    import divisions
    fig = plt.figure(figsize=(W, 1.7), layout='constrained')
    gs = fig.add_gridspec(1, 3, width_ratios=[1.35, 1, 1])
    a = fig.add_subplot(gs[0]); b = fig.add_subplot(gs[1]); c = fig.add_subplot(gs[2])
    # A: a host (horizontal) with two stems, the span between them is the element
    lam = 0.08
    a.add_patch(Rectangle((-0.05, 0.5 - lam / 2), 1.1, lam, fc=LIGHT, ec=INK, lw=0.6))
    for x in (0.2, 0.8):
        a.add_patch(Rectangle((x - lam / 2, 0.5 + lam / 2), lam, 0.38, fc=LIGHT, ec=INK, lw=0.6))
        a.add_patch(Rectangle((x - lam / 2, 0.5 - lam / 2), lam, lam, fc=INK, ec=INK, lw=0.6))
    a.annotate('', xy=(0.2, 0.38), xytext=(0.8, 0.38), arrowprops=dict(arrowstyle='<->', lw=0.6, color=INK))
    a.text(0.5, 0.31, r'span length $\ell$', ha='center', va='top', fontsize=7.5)
    a.annotate('', xy=(1.1, 0.5 - lam / 2), xytext=(1.1, 0.5 + lam / 2),
               arrowprops=dict(arrowstyle='<->', lw=0.6, color=INK, shrinkA=0, shrinkB=0))
    a.text(1.14, 0.5, r'$\lambda$', va='center', fontsize=7.5)
    a.text(0.2, 0.95, 'rigid\njoint', ha='center', va='bottom', fontsize=7)
    a.text(0.5, 0.14, r'$EA=E\lambda$,  $EI=E\lambda^3/12$', ha='center', fontsize=7)
    a.set_xlim(-0.08, 1.3); a.set_ylim(0.0, 1.12); schematic(a)
    a.set_title('Euler\u2013Bernoulli span', fontsize=8, pad=2)
    panel(a, 'A', x=0.0, y=1.0)
    g = divisions.run(60, 4, 'SR')
    draw_division(b, g['A'], g['B'])
    b.set_title('one cell ($T=60$)', fontsize=8, pad=2); panel(b, 'B', x=0.0, y=1.0)
    for sx in (1, -1):
        for sy in (1, -1):
            A = g['A'] * [sx, sy] + [0.5 * (1 - sx) * 2 * 0 + (0 if sx > 0 else 2), 0 if sy > 0 else 2]
            B = g['B'] * [sx, sy] + [0 if sx > 0 else 2, 0 if sy > 0 else 2]
            t = np.arange(1, 61); lw = 0.2 + 0.8 * t ** -0.5
            c.add_collection(LineCollection(np.stack([A, B], 1) / 2, linewidths=lw, colors=INK))
    for v in (0, 0.5, 1):
        c.plot([v, v], [0, 1], color=INK, lw=1.0); c.plot([0, 1], [v, v], color=INK, lw=1.0)
    c.add_patch(Rectangle((0, 0), 0.5, 0.5, fc=C[0], alpha=0.12, lw=0))
    c.set_xlim(-0.02, 1.02); c.set_ylim(-0.02, 1.02); schematic(c)
    c.set_title(r'$2\times2$ mirror supercell', fontsize=8, pad=2); panel(c, 'C', x=0.0, y=1.0)
    return save(fig, 'ch14_tiling')


def ch14_twolaws():
    """A: pinned ceiling n_max vs T (T^{1/4}); B: lowest resonance vs weakest-span prediction"""
    pin = jl(RB, 'pinned_all.json'); sp_ = jl(RB, 'spanmode.json')
    fig, (a, b) = figure(1, 2, 2.15)
    for r in ('SR', 'centroid', 'balanced', 'regular'):
        v = [x for x in pin if x['rule'] == r]
        Ts = sorted({x['T'] for x in v})
        a.plot(Ts, [np.mean([x['npin'] for x in v if x['T'] == T]) for T in Ts], **sty(r))
    tt = np.array([250, 3600]); a.plot(tt, 0.98 * tt ** 0.25, color=MUTED, lw=0.8, ls='--')
    a.text(1300, 4.9, r'$\propto T^{1/4}$', color=MUTED, fontsize=7)
    logx(a, [300, 1000, 3000]); a.set_yscale('log')
    a.set_yticks([3, 5, 10]); a.set_yticklabels(['3', '5', '10'])
    a.yaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
    a.set_xlabel('cuts $T$'); a.set_ylabel(r'pinned ceiling $n_{\max}$')
    panel(a, 'A')
    for r in RULES:
        v = [x for x in sp_ if x[0] == r]
        if v:
            b.scatter([x[4] for x in v], [x[3] for x in v], **sct(r, 6))
    allx = np.array([x[4] for x in sp_]); xx = np.array([allx.min() * 0.7, allx.max() * 1.4])
    b.plot(xx, xx, color=MUTED, lw=0.7, ls='--'); b.plot(xx, (math.pi / 4.730) ** 2 * xx, color=MUTED, lw=0.7, ls=':')
    b.text(0.05, 0.93, r'dashed: $\omega_1=\omega_{\rm span}$ (clamped)', transform=b.transAxes, color=MUTED, fontsize=6.5)
    b.text(0.05, 0.85, r'dotted: pinned limit $0.44\,\omega_{\rm span}$', transform=b.transAxes, color=MUTED, fontsize=6.5)
    b.set_xscale('log'); b.set_yscale('log')
    b.set_xlabel(r'weakest-span prediction $\omega_{\rm span}$'); b.set_ylabel(r'lowest resonance $\omega_1$')
    panel(b, 'B')
    rule_legend(fig, RULES, y=1.0)
    return save(fig, 'ch14_twolaws')


# =============================================================================== Chapter 15
def ch15_structures():
    """the six rules as frames, T = 300, line width = thickness for alpha = 1/2"""
    import divisions
    fig, axs = plt.subplots(2, 3, figsize=(W, 3.25), layout='constrained')
    for ax, r in zip(axs.ravel(), RULES):
        g = divisions.run(300, 3, r)
        draw_division(ax, g['A'], g['B'], w0=1.6, w1=0.12)
        c, m = RULE[r]
        ax.set_title(r, fontsize=8, pad=2, color=INK)
        ax.plot([0.04], [1.07], marker=m, color=c, ms=4, clip_on=False, transform=ax.transAxes)
    return save(fig, 'ch15_structures')


def ch15_phys():
    """A: index vs density; B: band edge at fixed index; C: band edge vs weakest-span prediction"""
    p = jl(RB, 'psweep_T1000.json'); vor = jl(RB, 'voronoi.json')
    bl = jl(RB, 'bloch2_T1000.json')
    bl = [x for x in bl if x['rule'] != 'rect'] + jl(RB, 'bloch2_rect.json')
    for r in ('SR', 'centroid', 'balanced'):
        bl += [x for x in jl(RB, f'bloch2_more_{r}.json') if x['rule'] == r]
    sp_ = jl(RB, 'spanmode_bloch2.json')
    fig, (a, b, c) = figure(1, 3, 2.25)
    for r in RULES:
        v = [x for x in p if x['rule'] == r and x['alpha'] == 0.0]
        qs = sorted({x['rho_t'] for x in v})
        rh = [np.mean([x['rho'] for x in v if x['rho_t'] == q]) for q in qs]
        a.plot(rh, [gm([x['n_mean'] for x in v if x['rho_t'] == q]) for q in qs], **sty(r))
    for name, mk in (('honeycomb', 'h'), ('triangular', '^'), ('square', 's')):
        v = [x for x in p if x['rule'] == name]
        a.plot([x['rho'] for x in v], [x['n_mean'] for x in v], color=MUTED, marker=mk, ms=3, lw=0.7, mfc='white')
    a.text(0.41, 1.45, 'lattices', color=MUTED, fontsize=6.5, ha='right')
    a.set_xlabel(r'density $\bar\rho$'); a.set_ylabel(r'index $\langle n\rangle$'); a.set_ylim(1, 8)
    panel(a, 'A', x=-0.3)
    curves = {}
    for x in bl:
        if x['resolved'] and x['omega_h'] > 0:
            curves.setdefault((x['rule'], x['seed'], x['dir']), []).append((x['n0'], x['omega_h']))
    grid = np.arange(2.0, 8.01, 0.25)
    for r in FRAME_RULES:
        G = []; M = []
        for n in grid:
            v = []
            for (rr, _, _), cv in curves.items():
                if rr != r:
                    continue
                cv = sorted(cv); xx = np.array([q[0] for q in cv]); yy = np.log([q[1] for q in cv])
                if xx.min() <= n <= xx.max():
                    v.append(np.interp(n, xx, yy))
            if len(v) >= 3:
                G.append(n); M.append(np.mean(v))
        if G:
            b.plot(G, np.exp(M), markevery=2, **sty(r))
    b.set_yscale('log'); b.set_xlabel(r'index $n$'); b.set_ylabel(r'band edge $\omega_h$')
    panel(b, 'B', x=-0.3)
    for r in ('SR', 'centroid', 'balanced'):
        v = [x for x in sp_ if x['rule'] == r and x['resolved'] and x['omega_h'] > 0]
        c.scatter([x['omega_span'] for x in v], [x['omega_h'] for x in v], **sct(r, 7))
    allx = [x['omega_span'] for x in sp_ if x['resolved'] and x['omega_h'] > 0]
    xx = np.array([0.7 * min(allx), 1.4 * max(allx)])
    c.plot(xx, xx, color=MUTED, lw=0.7, ls='--'); c.plot(xx, (math.pi / 4.730) ** 2 * xx, color=MUTED, lw=0.7, ls=':')
    c.set_xscale('log'); c.set_yscale('log'); c.set_xlim(*xx)
    c.set_xlabel(r'$\omega_{\rm span}$'); c.set_ylabel(r'$\omega_h$')
    panel(c, 'C', x=-0.3)
    rule_legend(fig, RULES, y=1.0)
    return save(fig, 'ch15_phys')


def ch15_tradeoff():
    """per cell (alpha = 0): isotropy and lowest resonance against the index"""
    p = jl(RB, 'psweep_T1000.json')
    fig, (a, b) = figure(1, 2, 2.15)
    for r in RULES:
        v = [x for x in p if x['rule'] == r and x['alpha'] == 0.0]
        a.scatter([x['n_mean'] for x in v], [x['eta_n'] for x in v], **sct(r, 7))
        b.scatter([x['n_mean'] for x in v], [x['omega1'] for x in v], **sct(r, 7))
    a.axhline(0.8, color=MUTED, lw=0.6, ls=':'); a.text(7.6, 0.82, 'nearly isotropic', color=MUTED, fontsize=6.5, ha='right')
    a.set_xlabel(r'index $\langle n\rangle$'); a.set_ylabel(r'isotropy $\eta_n$'); a.set_ylim(0, 1.02)
    b.set_xlabel(r'index $\langle n\rangle$'); b.set_ylabel(r'lowest resonance $\omega_1$'); b.set_yscale('log')
    for ax in (a, b):
        ax.set_xlim(1, 8)
    panel(a, 'A'); panel(b, 'B')
    rule_legend(fig, RULES, y=1.0)
    return save(fig, 'ch15_tradeoff')


def ch15_link():
    """A: span tail; B: bending collapse on lambda/l_*; C: the cut-angle family"""
    F = jl(RB, 'net_fig.json'); Cp = jl(RB, 'collapse_pin.json')['fig']
    fig, (a, b, c) = figure(1, 3, 2.3)
    for r in RULES:
        d = F['dist'][r]; g = np.array(d['span_grid']); y = np.array(d['span_ccdf']); m = (y > 0) & (g >= 0.3)
        a.plot(g[m], y[m], markevery=10, **sty(r, ms=3))
    a.set_xscale('log'); a.set_yscale('log'); a.set_ylim(1e-5, 1.5); a.set_xlim(0.3, 300)
    a.set_xlabel(r'span $\ell\sqrt{T}$'); a.set_ylabel(r'$P(\ell\sqrt{T}\geq x)$')
    panel(a, 'A', x=-0.3)
    for q in Cp['pts']:
        if q['T'] != 1000 or q['b'] <= 0:
            continue
        if q['rule'] == 'kappa':
            b.scatter(q['x'], q['b'], s=5, marker='.', color=MUTED, linewidths=0)
        else:
            b.scatter(q['x'], q['b'], **sct(q['rule'], 7))
    xs = [q['x'] for q in Cp['pts'] if q['T'] == 1000]
    xx = np.geomspace(min(xs) * 0.8, max(xs) * 1.2, 50)
    b.plot(xx, Cp['c'] * xx ** Cp['q'], color=INK, lw=0.8)
    b.set_xscale('log'); b.set_yscale('log')
    b.set_xlabel(r'slenderness $\lambda/\ell_*$'); b.set_ylabel(r'$\langle n\rangle^{-2}-s_{\rm pin}$')
    panel(b, 'B', x=-0.3)
    K = F['kappa']; ks = sorted({x['kappa'] for x in K})
    mean = lambda f: np.array([np.mean([x[f] for x in K if x['kappa'] == k]) for k in ks])
    series = [(mean('n') / mean('n')[0], r'$\langle n\rangle/\langle n\rangle_0$'),
              (mean('l_star') / mean('l_star')[0], r'$\ell_*/\ell_{*,0}$'),
              (mean('eta'), r'$\eta_n$'), (mean('fabric4'), r'$a_4$')]
    greys = [INK, '#555555', '#888888', '#aaaaaa']
    for i, (y, lab) in enumerate(series):
        c.plot(ks, y, color=greys[i], marker=['o', 's', '^', 'D'][i], ls=LS[i], ms=3.0, lw=1.0, mfc='white')
        c.text(ks[-1] + 0.04, y[-1] + (0.07 if i == 1 else (-0.07 if i == 0 else 0)), lab, color=INK,
               fontsize=6.5, va='center')
    c.set_xlim(-0.03, 1.32); c.set_ylim(0, 2.1)
    c.set_xlabel(r'cut-angle spread $\kappa$'); c.set_ylabel('value')
    panel(c, 'C', x=-0.3)
    rule_legend(fig, RULES, extra=[(Line2D([], [], color=MUTED, marker='.', ls='none'), r'$\kappa$ family')],
                ncol=7, y=1.0)
    return save(fig, 'ch15_link')


def ch15_kappa():
    """the cut-angle family: balanced (kappa = 0) to centroid (kappa = 1), T = 300"""
    import divisions
    ks = [0.0, 0.25, 0.5, 0.75, 1.0]
    fig, axs = plt.subplots(1, 5, figsize=(W, 1.2), layout='constrained')
    for ax, k in zip(axs, ks):
        g = divisions.run(300, 3, ('area', 'centroid', ('perpmix', k)))
        draw_division(ax, g['A'], g['B'], w0=1.2, w1=0.12)
        ax.set_title(r'$\kappa=%g$' % k, fontsize=7.5, pad=2)
    return save(fig, 'ch15_kappa')


def ch15_lens():
    """a Luneburg lens design from balanced tiles: calibration n(rho) of one tile and the tile densities"""
    d = jl(RB, 'lens.json')['balanced']; cal = jl(RB, 'lens_calib.json')['balanced']
    rho = np.array(d['rho_map']); R = d['R']; xc, yc = d['xc'], d['yc']; nb = d['nb']
    fig, (a, b) = figure(1, 2, 2.2)
    a.axhspan(nb, nb * math.sqrt(2), color=LIGHT, lw=0)
    a.plot(cal['rho_int'], cal['n'], color=C[4], marker=RULE['balanced'][1], ms=3.6, lw=1.1)
    a.text(0.27, nb * math.sqrt(2) - 0.08, r'needed: $n_b$ to $\sqrt{2}\,n_b$', ha='right', va='top', fontsize=6.5, color=INK)
    logx(a, [0.02, 0.05, 0.1, 0.2])
    a.set_xlabel(r'tile density $\bar\rho$'); a.set_ylabel(r'index $\langle n\rangle$ of one tile')
    panel(a, 'A')
    im = b.imshow(rho.T, origin='lower', cmap='Blues', extent=(0, rho.shape[0], 0, rho.shape[1]))
    b.add_patch(Circle((xc, yc), R, fill=False, ec=C[1], lw=0.9, ls='--'))
    b.set_aspect('equal'); b.set_xticks([]); b.set_yticks([])
    for sp_ in b.spines.values():
        sp_.set_visible(False)
    cb = fig.colorbar(im, ax=b, shrink=0.85, pad=0.02); cb.set_label(r'tile density $\bar\rho$', fontsize=7)
    cb.ax.tick_params(labelsize=6.5)
    panel(b, 'B', x=-0.05)
    return save(fig, 'ch15_lens')


# =============================================================================== Chapter 16
def _spanning(A, B, tol=1e-9):
    """straight lines that span the unit square: collinear walls merged, frame excluded"""
    lines = []
    for ax in (0, 1):                       # ax = 0: vertical walls (constant x)
        o = 1 - ax
        m = np.abs(A[:, ax] - B[:, ax]) < tol
        keys = np.round(A[m, ax], 9)
        for k in np.unique(keys):
            sel = np.where(m)[0][keys == k]
            iv = sorted((min(A[i, o], B[i, o]), max(A[i, o], B[i, o])) for i in sel)
            lo, hi = iv[0]; ok = lo < tol
            for a_, b_ in iv[1:]:
                if a_ <= hi + tol:
                    hi = max(hi, b_)
                else:
                    ok = False; break
            if ok and hi > 1 - tol and 0 < k < 1:
                lines.append((ax, k))
    return lines


def ch16_lines():
    """aligned and anti-aligned golden divisions with their spanning lines"""
    import qdiv
    TAU = qdiv.TAU
    T = 233
    fig, axs = plt.subplots(1, 2, figsize=(W, 2.35), layout='constrained')
    out = {}
    for ax, (lab, rule) in zip(axs, (('aligned', ('largest', TAU ** -2, 'perp')),
                                     ('anti-aligned', ('largest', ('avoid', TAU ** -2, 'low'), 'perp')))):
        g = qdiv.run(T, rule, seed=2)
        ax.add_collection(LineCollection(np.stack([g['A'], g['B']], 1), colors='#9a9a96', linewidths=0.45))
        ax.plot([0, 1, 1, 0, 0], [0, 0, 1, 1, 0], color=INK, lw=1.2)
        L = _spanning(g['A'], g['B'])
        for o, k in L:
            if o == 0:
                ax.plot([k, k], [0, 1], color=C[1], lw=1.3)
            else:
                ax.plot([0, 1], [k, k], color=C[1], lw=1.3)
        out[lab] = len(L)
        ax.set_xlim(-0.02, 1.02); ax.set_ylim(-0.02, 1.02); schematic(ax)
        ax.set_title(r'golden, %s: $m=%d$' % (lab, len(L)), fontsize=8, pad=3)
    panel(axs[0], 'A', x=0.0, y=1.0); panel(axs[1], 'B', x=0.0, y=1.0)
    return save(fig, 'ch16_lines'), out


def ch16_stiffness():
    """A: pinned ceiling vs T by class (lines) and rigid-joint index (squares);
    B: stretching share s/(1-s) against x = rho^2 T^{1/2}"""
    ce = jl(RC, 'ceiling.json'); m3 = jl(RC, 'mech3.json')
    SC = [('golden', 'golden, aligned', C[0], 'o', '-'),
          ('r0.3', r'$r_0=0.3$, aligned', C[0], 'v', '--'),
          ('golden-side', 'golden, random side', C[2], '^', '-.'),
          ('golden-avoid', 'golden, anti-aligned', C[1], 'D', '-'),
          ('plastic51-avoid', '(5,1), anti-aligned', C[1], 's', '--'),
          ('uniform', 'uniform split', C[3], 'P', ':')]
    fig, (a, b) = figure(1, 2, 2.4)
    for nm, lab, c, mk, ls in SC:
        Ts = sorted({o['T'] for o in ce if o['rule'] == nm})
        nx = [np.mean([o['nmax_x'] for o in ce if o['rule'] == nm and o['T'] == T]) for T in Ts]
        a.plot(Ts, nx, color=c, marker=mk, ls=ls, ms=3, lw=1.0, mfc=c if 'avoid' not in nm else 'white', label=lab)
    Tg = np.array([1e3, 1e6]); a.plot(Tg, 1.45 * Tg ** 0.25, color=MUTED, lw=0.6)
    a.text(3e4, 24, r'$\propto T^{1/4}$', color=MUTED, fontsize=7)

    def m3get(nm, rho, key, model='EB'):
        Ts = sorted({o['T'] for o in m3 if o['rule'] == nm})
        return Ts, [np.mean([o[key] for o in m3 if o['rule'] == nm and o['T'] == T and o['rho_t'] == rho
                             and o['model'] == model]) for T in Ts]
    for nm, c, mk in (('golden', C[0], 'o'), ('golden-avoid', C[1], 'D'), ('uniform', C[3], 'P')):
        Ts, nx = m3get(nm, 0.1, 'n_x')
        a.plot(Ts, nx, ls=':', marker='s', ms=3.2, color=c, mfc='white', lw=0.8)
    a.set_xscale('log'); a.set_yscale('log'); a.set_xlabel('cuts $T$'); a.set_ylabel(r'index along $x$')
    a.set_yticks([1, 2, 5, 10, 20, 50]); a.set_yticklabels(['1', '2', '5', '10', '20', '50'])
    a.yaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
    panel(a, 'A')
    M3 = [('golden', C[0], 'o'), ('golden-avoid', C[1], 'D'), ('(5,1)-avoid', C[1], 's'),
          ('(3,2)-avoid', C[4], '^'), ('uniform', C[3], 'P')]
    for nm, c, mk in M3:
        for rho in (0.05, 0.1, 0.2):
            Ts, s = m3get(nm, rho, 'pin_ratio'); s = np.array(s); x = rho ** 2 * np.sqrt(Ts)
            b.plot(x, s / (1 - s), mk, ms=3, color=c, mfc=c if 'avoid' not in nm else 'white', ls='none')
    xg = np.array([0.02, 6]); b.plot(xg, 0.17 / xg, color=MUTED, lw=0.6)
    b.text(0.05, 1.3, r'$\propto x^{-1}$', color=MUTED, fontsize=7)
    b.set_xscale('log'); b.set_yscale('log'); b.set_xlabel(r'$x=\bar\rho^{2}T^{1/2}$'); b.set_ylabel(r'$s/(1-s)$')
    panel(b, 'B')
    h, l = a.get_legend_handles_labels()
    h += [Line2D([], [], color=C[4], ls='none', marker='^', ms=3, mfc='white'),
          Line2D([], [], color=MUTED, ls=':', marker='s', ms=3, mfc='white')]
    l += ['(3,2), anti-aligned', r'rigid joints, $\bar\rho=0.1$']
    fig.legend(h, l, loc='outside upper center', ncol=3, frameon=False, fontsize=6.5,
               handlelength=2.0, columnspacing=0.9)
    return save(fig, 'ch16_stiffness')


def ch16_pinned():
    """schematic of the pinned argument: a horizontal strain moves short horizontal lines rigidly;
    only a spanning line stretches"""
    fig, axs = figure(1, 2, 1.9)
    for ax, strained in zip(axs, (False, True)):
        e = 0.12 if strained else 0.0
        # frame and a spanning line (y = 0.5) stretch; a short line (y = 0.75) between two verticals
        xs = np.array([0.0, 1.0]) * (1 + e)
        ax.plot([0, 1 + e, 1 + e, 0, 0], [0, 0, 1, 1, 0], color=INK, lw=1.4)
        ax.plot([0, 1 + e], [0.5, 0.5], color=C[1], lw=1.6)
        ax.plot([0.3 + (0.3 * e if strained else 0), 0.3 + (0.3 * e if strained else 0)], [0.5, 1], color=INK, lw=0.9)
        ax.plot([0.7 + (0.3 * e if strained else 0), 0.7 + (0.3 * e if strained else 0)], [0.5, 1], color=INK, lw=0.9)
        sh = 0.3 * e if strained else 0
        ax.plot([0.3 + sh, 0.7 + sh], [0.75, 0.75], color=C[0], lw=1.6)
        ax.plot([0.55 * (1 + e), 0.55 * (1 + e)], [0, 0.5], color=INK, lw=0.9)
        ax.set_xlim(-0.08, 1.25); ax.set_ylim(-0.1, 1.12); schematic(ax)
        if strained:
            ax.add_patch(FancyArrowPatch((1.14, 0.25), (1.24, 0.25), arrowstyle='-|>', mutation_scale=7, lw=0.8, color=INK))
            ax.text(0.5 + sh, 0.79, 'translates', ha='center', fontsize=6.5, color=C[0])
            ax.text(0.5, 0.44, 'stretches', ha='center', va='top', fontsize=6.5, color=C[1])
        ax.set_title('horizontal strain' if strained else 'reference', fontsize=8, pad=2)
    panel(axs[0], 'A', x=0.0, y=1.0); panel(axs[1], 'B', x=0.0, y=1.0)
    return save(fig, 'ch16_pinned')


# =============================================================================== Chapter 17
def ch17_junction():
    """schematic: what a scalar field and a spin wave see at a T junction"""
    fig, axs = figure(1, 2, 1.85)
    for ax, kind in zip(axs, ('scalar', 'spin')):
        ax.plot([0, 1], [0.3, 0.3], color=INK, lw=1.6); ax.plot([0.5, 0.5], [0.3, 1.0], color=INK, lw=1.6)
        ax.plot([0.5], [0.3], 'o', color=INK, ms=4)
        if kind == 'scalar':
            for (x0, y0, x1, y1) in ((0.05, 0.38, 0.42, 0.38), (0.58, 0.38, 0.95, 0.38), (0.58, 0.4, 0.58, 0.95)):
                ax.add_patch(FancyArrowPatch((x0, y0), (x1, y1), arrowstyle='<|-|>', mutation_scale=6, lw=0.7, color=C[0]))
            ax.text(0.5, 0.12, 'one amplitude shared by all wires', ha='center', fontsize=7, color=MUTED)
            ax.set_title('scalar field (out-of-plane precession)', fontsize=7.5, pad=2)
        else:
            ax.add_patch(FancyArrowPatch((0.05, 0.38), (0.95, 0.38), arrowstyle='<|-|>', mutation_scale=6, lw=0.8, color=C[1]))
            ax.plot([0.58, 0.58], [0.45, 0.95], color=C[1], lw=0.7, ls=':')
            ax.text(0.62, 0.7, 'free end', fontsize=6.5, color=C[1])
            ax.text(0.5, 0.12, 'in-plane precession passes straight on', ha='center', fontsize=7, color=MUTED)
            ax.set_title('spin wave (in-plane precession)', fontsize=7.5, pad=2)
        ax.set_xlim(-0.05, 1.05); ax.set_ylim(0.0, 1.05); schematic(ax)
    panel(axs[0], 'A', x=-0.02, y=1.1); panel(axs[1], 'B', x=-0.02, y=1.1)
    return save(fig, 'ch17_junction')


def ch17_gauge():
    """schematic: bending straight lines while keeping wire lengths, connectivity and cell areas"""
    fig, axs = figure(1, 2, 1.9)
    xs = [0.0, 0.42, 1.0]; ys = [0.0, 0.62, 1.0]
    for ax, bent in zip(axs, (False, True)):
        def path(p, q, ax_=ax, col=INK, lw=1.1):
            if not bent:
                ax_.plot([p[0], q[0]], [p[1], q[1]], color=col, lw=lw)
            else:
                s = np.linspace(0, 1, 40); d = np.array(q) - np.array(p); L = np.hypot(*d)
                n = np.array([-d[1], d[0]]) / L
                ax_.plot(p[0] + s * d[0] + 0.05 * np.sin(2 * np.pi * s) * n[0],
                         p[1] + s * d[1] + 0.05 * np.sin(2 * np.pi * s) * n[1], color=col, lw=lw)
        for y in ys:
            path((0, y), (1, y), col=C[1] if y == 0.62 else INK)
        for x in xs:
            path((x, 0), (x, 1))
        path((0.42, 0.3), (1.0, 0.3)); path((0.7, 0.62), (0.7, 1.0))
        ax.set_xlim(-0.08, 1.08); ax.set_ylim(-0.08, 1.12); schematic(ax)
        ax.set_title('straight lines' if not bent else 'lines bent, lengths and areas kept', fontsize=7.5, pad=2)
    panel(axs[0], 'A', x=0.0, y=1.0); panel(axs[1], 'B', x=0.0, y=1.0)
    return save(fig, 'ch17_gauge')


def ch17_spinwave():
    """participation fraction of spin-wave modes against T, and against frequency at T = 16000"""
    d = {}
    for s in 'AB':
        d.update(jl(RC, 'spinwave_avg%s.json' % s))
    S = [('periodic', 'periodic', C[0], 's', '-', True),
         ('golden-aligned', 'golden, aligned', C[0], 'o', '--', True),
         ('r0.3-aligned', r'$r_0=0.3$, aligned', C[2], '^', '-.', True),
         ('golden-anti', 'golden, anti-aligned', C[1], 'D', '-', False),
         ('uniform', 'uniform split', C[3], 'P', ':', True),
         ('SR', 'SR', C[4], 'v', (0, (5, 1.5, 1, 1.5)), True)]
    fig, (a, b) = figure(1, 2, 2.35)
    for key, lab, c, mk, ls, fill in S:
        rows = [v for v in d.values() if v['rule'] == key]
        Ts = sorted({v['T'] for v in rows})
        G = [[v['gm'] for v in rows if v['T'] == T] for T in Ts]
        m = np.array([gm(g) for g in G])
        lo = m - np.array([min(g) for g in G]); hi = np.array([max(g) for g in G]) - m
        a.errorbar(Ts, m, yerr=[lo, hi], color=c, marker=mk, ls=ls, ms=3.2, lw=1.0, capsize=0,
                   mfc=c if fill else 'white', label=lab)
        r16 = [v for v in rows if v['T'] == 16000]
        med = np.exp(np.mean([np.log(v['med']) for v in r16], axis=0))
        b.plot(r16[0]['oms'], med, color=c, marker=mk, ls=ls, ms=3.2, lw=1.0, mfc=c if fill else 'white')
    x = np.array([1000, 16000]); a.plot(x, 0.0022 * (x / 1000.0) ** -1, color=MUTED, lw=0.7, ls=':')
    a.text(1200, 0.0007, r'$\propto T^{-1}$', color=MUTED, fontsize=7)
    a.set_xscale('log'); a.set_yscale('log'); a.set_xlabel('cuts $T$'); a.set_ylabel('participation fraction')
    b.set_yscale('log'); b.set_xlabel(r'frequency $\omega$'); b.set_ylabel('participation fraction')
    b.set_title('$T=16000$', fontsize=7, pad=2, color=MUTED)
    panel(a, 'A'); panel(b, 'B')
    fig.legend(*a.get_legend_handles_labels(), loc='outside upper center', ncol=3,
               frameon=False, fontsize=6.5, handlelength=2.2, columnspacing=1.0)
    return save(fig, 'ch17_spinwave')


def ch17_modes():
    """one spin-wave mode near omega = 6 on aligned and anti-aligned golden divisions, T = 233"""
    import supercond as sc
    import spinwave as sw
    fig, axs = plt.subplots(1, 2, figsize=(W, 2.45), layout='constrained')
    info_out = {}
    for ax, (nm, lab) in zip(axs, (('golden-aligned', 'golden, aligned'), ('golden-anti', 'golden, anti-aligned'))):
        T = 233
        g = sc.CASES[nm](T); X, S = sw.network(g, T)
        Ku, Kw, G, info = sw.assemble(X, S)
        om, U, Wm = sw.spectrum_dense(Ku, Kw, G)
        pr = sw.density(U, Wm, om, info)
        # mode with frequency closest to 6 among those with the median participation of its window
        win = np.where((om > 5.5) & (om < 6.5))[0]
        k = win[np.argsort(pr[win])[len(win) // 2]]
        Wv = (Wm @ U[:, [k]]) * om[k]
        Eu, Ew, El = info['Eu'], info['Ew'], info['El']
        def val(end, V):
            return sum(cf * V[i, 0] for i, cf in end)
        u0 = np.array([val(e[0], U[:, [k]]) for e in Eu]); u1 = np.array([val(e[1], U[:, [k]]) for e in Eu])
        Jw = np.array(Ew); w0 = Wv[Jw[:, 0], 0]; w1 = Wv[Jw[:, 1], 0]
        rho = (u0 ** 2 + u0 * u1 + u1 ** 2 + w0 ** 2 + w0 * w1 + w1 ** 2) / 3
        rho = rho / rho.max()
        # element geometry: subdivide each wire
        seg = info['Eseg']
        segs = []; rr = []
        cnt = {}
        for e, s_ in enumerate(seg):
            cnt.setdefault(s_, []).append(e)
        for s_, es in cnt.items():
            p, q = X[S[s_, 0]], X[S[s_, 1]]
            n = len(es)
            for i, e in enumerate(es):
                segs.append((p + (q - p) * i / n, p + (q - p) * (i + 1) / n)); rr.append(rho[e])
        segs = np.array(segs) / np.sqrt(T + 1); rr = np.array(rr)
        ax.add_collection(LineCollection(segs, colors=LIGHT, linewidths=0.4))
        o = np.argsort(rr)
        ax.add_collection(LineCollection(segs[o], colors=plt.get_cmap('Blues')(0.25 + 0.75 * rr[o]),
                                         linewidths=0.4 + 2.2 * rr[o]))
        ax.set_xlim(-0.02, 1.02); ax.set_ylim(-0.02, 1.02); schematic(ax)
        ax.set_title(r'%s: $\omega=%.2f$, participation %.3f' % (lab, om[k], pr[k]), fontsize=7.5, pad=3)
        info_out[nm] = (float(om[k]), float(pr[k]))
    panel(axs[0], 'A', x=0.0, y=1.0); panel(axs[1], 'B', x=0.0, y=1.0)
    return save(fig, 'ch17_modes'), info_out


def ch17_3d():
    """three dimensions: index vs density (plates, struts) and lowest resonance vs index"""
    pl = jl(RB, 'sweep3d_T300.json'); st = jl(RB, 'skel3d_T300.json')
    rules = [r for r in RULES if r != 'uniform']
    fig, (a, b) = figure(1, 2, 2.3)
    for r in rules:
        for rows, ls, fill in ((pl, '-', True), (st, ':', False)):
            v = [x for x in rows if x['rule'] == r and x['alpha'] == 0]
            qs = sorted({x['rho_t'] for x in v})
            rh = [np.mean([x['rho'] for x in v if x['rho_t'] == q]) for q in qs]
            a.plot(rh, [gm([x['n_mean'] for x in v if x['rho_t'] == q]) for q in qs],
                   **sty(r, ls=ls, mfc=RULE[r][0] if fill else 'white'))
        v = [x for x in pl if x['rule'] == r]
        b.scatter([x['n_mean'] for x in v], [x['omega1'] for x in v], **sct(r, 8))
    logx(a, [0.01, 0.03, 0.1, 0.2]); a.set_ylim(1, 4)
    a.set_xlabel(r'density $\bar\rho$'); a.set_ylabel(r'index $\langle n\rangle$')
    b.set_xlabel(r'index $\langle n\rangle$ (plates)'); b.set_ylabel(r'lowest resonance $\omega_1$'); b.set_yscale('log')
    panel(a, 'A'); panel(b, 'B')
    rule_legend(fig, rules, extra=[(Line2D([], [], color=MUTED, ls='-'), 'plates'),
                                   (Line2D([], [], color=MUTED, ls=':'), 'struts')], ncol=7, y=1.0)
    return save(fig, 'ch17_3d')


ALL = [ch14_maxwell, ch14_stretchbend, ch14_tiling, ch14_twolaws,  # ch17_modes: not used (not illustrative at T=233)
       ch15_structures, ch15_phys, ch15_tradeoff, ch15_link, ch15_kappa, ch15_lens,
       ch16_lines, ch16_pinned, ch16_stiffness,
       ch17_junction, ch17_gauge, ch17_spinwave, ch17_3d]

if __name__ == '__main__':
    names = sys.argv[1:] or [f.__name__ for f in ALL]
    for nm in names:
        print(nm, globals()[nm]())
