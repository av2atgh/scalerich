"""Figures for Chapters 1-4 (book measure). Run: python figs_ch01-04.py [name ...]

Data: fresh runs of the repository engines beyond/divisions.py (six rules, kappa family),
classes/qdiv.py (split-law rules), bio/model/pargrow.py (Gilbert limit), and a small
general engine below (engine `div`) for selection laws, angle sets and fields that
divisions.py does not expose. 3D crossing numbers are read from d3/results/cells.txt.
"""
import os, sys, math, re
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from bookstyle import *
from matplotlib.patches import Polygon as MPoly
from matplotlib.collections import LineCollection
sys.path.insert(0, os.path.join(REPO, 'beyond'))
sys.path.insert(0, os.path.join(REPO, 'classes'))
import divisions as DV
import qdiv as QD

CACHE = os.path.join(HERE, 'cache_ch01-04.npz')
SQ = np.array([[0., 0.], [1., 0.], [1., 1.], [0., 1.]])
TAU = (1 + 5 ** 0.5) / 2


# ----------------------------------------------------------------------------- helpers
def frame(ax, lw=0.8):
    ax.plot([0, 1, 1, 0, 0], [0, 0, 1, 1, 0], color=INK, lw=lw, solid_capstyle='projecting', zorder=3)
    ax.set_xlim(-0.02, 1.02); ax.set_ylim(-0.02, 1.02); schematic(ax)


def segs_of(r, T=None):
    T = len(r['A']) if T is None else T
    return [(r['A'][t, 0], r['A'][t, 1], r['B'][t, 0], r['B'][t, 1]) for t in range(T)]


def draw_div(ax, r, T=None, alpha=0.5, wmax=1.5, wmin=0.25, color=INK):
    s = segs_of(r, T)
    n = len(s)
    if n:
        # absolute painting: the wall born at step t has width wmax (t+1)^-alpha (floor wmin),
        # so the same wall has the same width in every panel
        w = np.maximum(wmax * (np.arange(n) + 1.0) ** (-alpha), wmin) if alpha > 0 else np.full(n, 0.6)
        walls(ax, s, widths=w, color=color)
    frame(ax)


def split_poly(poly, p, d):
    """Split convex poly by the line through p with direction d (uses divisions._clip)."""
    m = len(poly)
    i, sP, j, sQ = DV._clip(poly, p, d)
    P = p + sP * d; Q = p + sQ * d
    idx0 = [(i + 1 + k) % m for k in range((j - i) % m)]
    p0 = np.vstack([P] + [poly[k] for k in idx0] + [Q])
    idx1 = [(j + 1 + k) % m for k in range((i - j) % m)]
    p1 = np.vstack([Q] + [poly[k] for k in idx1] + [P])
    return p0, p1, P, Q, i, j


def perim(poly):
    return np.linalg.norm(np.roll(poly, -1, 0) - poly, axis=1).sum()


def width(poly, th):
    nrm = np.array([-math.sin(th), math.cos(th)])
    pr = poly @ nrm
    return pr.max() - pr.min(), pr.min(), nrm


def div(T, seed=0, select='area', q=1.0, angle='uniform', where='point'):
    """General engine: select 'area'|'perimeter'|'power'(A^q)|'uniform'; angle 'uniform' |
    ('set', [angles]) | ('vonmises', kappa) | ('field', f(x,y)); the chord passes through a uniform point
    (or the centroid, where='centroid')."""
    rng = np.random.default_rng(seed)
    polys = [SQ.copy()]
    out = dict(A=np.zeros((T, 2)), B=np.zeros((T, 2)), parent=np.zeros(T, int), frac=np.zeros(T),
               child=np.zeros((T, 2), int), point=np.zeros((T, 2)))
    leaves = [0]
    for t in range(T):
        a = np.array([DV._moments(polys[c])[0] for c in leaves])
        if select == 'area':
            w = a
        elif select == 'power':
            w = a ** q
        elif select == 'perimeter':
            w = np.array([perim(polys[c]) for c in leaves])
        else:
            w = np.ones(len(leaves))
        k = rng.choice(len(leaves), p=w / w.sum()); c = leaves[k]
        poly = polys[c]
        if True:
            if where == 'centroid':
                p = DV._moments(poly)[1]
            else:
                p = DV._sample(poly, rng)
            if angle == 'uniform':
                th = rng.random() * np.pi
            elif angle[0] == 'set':
                th = angle[1][rng.integers(len(angle[1]))]
            elif angle[0] == 'vonmises':
                th = 0.5 * rng.vonmises(0.0, angle[1])
            else:
                th = angle[1](p[0], p[1])
            d = np.array([math.cos(th), math.sin(th)])
        p0, p1, P, Q, i, j = split_poly(poly, p, d)
        a0 = DV._moments(p0)[0]; a1 = DV._moments(p1)[0]
        n0 = len(polys); polys += [p0, p1]
        leaves[k] = n0; leaves.append(n0 + 1)
        out['A'][t] = P; out['B'][t] = Q; out['parent'][t] = c; out['frac'][t] = a0 / (a0 + a1)
        out['child'][t] = (n0, n0 + 1); out['point'][t] = p
    out['polys'] = polys; out['leaves'] = leaves
    return out


def corner_flags(r):
    """For each cut: (parent corner number, 1 if the chord joins two adjacent sides)."""
    n = np.zeros(len(r['A']), int); f = np.zeros(len(r['A']), int)
    for t, poly in enumerate(r['cell']):
        m = len(poly)
        def edge(pt):
            e = np.roll(poly, -1, 0) - poly; w = pt - poly
            u = np.clip((w * e).sum(1) / (e * e).sum(1), 0, 1)
            dist = np.linalg.norm(w - u[:, None] * e, axis=1)
            return int(np.argmin(dist))
        i, j = edge(r['A'][t]), edge(r['B'][t])
        n[t] = m; f[t] = int((j - i) % m in (1, m - 1))
    return n, f


def clip_poly(poly, nrm, c):
    """Part of a convex polygon with x.nrm <= c."""
    out = []; m = len(poly)
    for k in range(m):
        a, b = poly[k], poly[(k + 1) % m]
        fa, fb = a @ nrm - c, b @ nrm - c
        if fa <= 0:
            out.append(a)
        if fa * fb < 0:
            out.append(a + (b - a) * fa / (fa - fb))
    return np.array(out)


def halfplane_area(poly, nrm, c):
    """Area of the part of a convex polygon with x.nrm <= c (Sutherland-Hodgman clip)."""
    out = []
    m = len(poly)
    for k in range(m):
        a, b = poly[k], poly[(k + 1) % m]
        fa, fb = a @ nrm - c, b @ nrm - c
        if fa <= 0:
            out.append(a)
        if fa * fb < 0:
            out.append(a + (b - a) * fa / (fa - fb))
    if len(out) < 3:
        return 0.0
    out = np.array(out); x, y = out[:, 0], out[:, 1]
    return 0.5 * abs((x * np.roll(y, -1) - np.roll(x, -1) * y).sum())


def pcorner_formula(poly, nphi=1440):
    """Eq. (4.5): (1/(pi A)) int_0^pi [A_lo + A_hi] dphi for a convex polygon."""
    x, y = poly[:, 0], poly[:, 1]
    A = 0.5 * abs((x * np.roll(y, -1) - np.roll(x, -1) * y).sum()); tot = 0.0
    for ph in (np.arange(nphi) + 0.5) * np.pi / nphi:
        nrm = np.array([-math.sin(ph), math.cos(ph)])
        pr = np.sort(poly @ nrm)
        tot += halfplane_area(poly, nrm, pr[1]) + (A - halfplane_area(poly, nrm, pr[-2]))
    return tot / nphi / A


def regular(n):
    th = 2 * np.pi * np.arange(n) / n + np.pi / n
    return np.c_[np.cos(th), np.sin(th)]


def cached(key, fn):
    data = dict(np.load(CACHE, allow_pickle=True)) if os.path.exists(CACHE) else {}
    if key not in data:
        data[key] = np.array(fn(), dtype=object)
        np.savez(CACHE, **data)
    return data[key].item() if data[key].dtype == object and data[key].shape == () else data[key]


def big_runs():
    def mk():
        res = {}
        for rule in DV.RULES:
            r = DV.run(20000, 1, rule)
            n, f = corner_flags(r) if rule == 'SR' else (None, None)
            res[rule] = dict(frac=r['frac'], cut_depth=r['cut_depth'], leaf_area=r['leaf_area'],
                             leaf_depth=r['leaf_depth'], nside=np.array([len(p) for p in r['leaf_polys']]),
                             cn=n, cf=f)
        return res
    return cached('big', mk)


# ============================================================================ Chapter 1
def ch01_snapshots():
    r = DV.run(256, 7, 'SR')
    Ts = [1, 2, 4, 8, 32, 256]
    fig, axs = figure(1, 6, 1.02)
    for ax, T in zip(axs, Ts):
        draw_div(ax, r, T, alpha=0.5, wmax=1.6, wmin=0.3)
        ax.set_title(rf'$T={T}$', pad=2)
    return save(fig, 'ch01_snapshots')


def ch01_anatomy():
    t = 9
    for seed in range(200):      # a step that cuts a sizeable interior cell between two walls
        r = DV.run(t + 1, seed, 'SR')
        if (DV._moments(r['cell'][t])[0] > 0.07 and r['hostA'][t] >= 0 and r['hostB'][t] >= 0
                and len(r['cell'][t]) >= 4):
            break
    poly = r['cell'][t]; p = r['point'][t]; P, Q = r['A'][t], r['B'][t]
    d = (Q - P) / np.linalg.norm(Q - P)
    fig, axs = figure(1, 4, 1.45)
    titles = ['1  select a cell', '2  point and angle', '3  cut to the first walls', '4  two daughters']
    for k, ax in enumerate(axs):
        walls(ax, segs_of(r, t), widths=[0.9] * t, color=INK)
        frame(ax)
        ax.set_title(titles[k], pad=2, fontsize=7.5)
        if k <= 2:
            ax.add_patch(MPoly(poly, closed=True, fc=LIGHT, ec='none', zorder=1))
        if k >= 1 and k <= 2:
            ax.plot(*p, 'o', ms=3, color=C[1], zorder=5)
        if k == 1:
            _, _, L0, L1, *_ = split_poly(SQ, p, d)          # the full line, clipped to the window
            ax.plot([L0[0], L1[0]], [L0[1], L1[1]], ls='--', lw=0.7, color=C[1], zorder=4)
            ax.set_xlim(-0.02, 1.02); ax.set_ylim(-0.02, 1.02)
        if k >= 2:
            ax.plot([P[0], Q[0]], [P[1], Q[1]], color=C[1], lw=1.4, zorder=5)
            for X in (P, Q):
                ax.plot(*X, 's', ms=3.2, mfc='white', mec=C[1], mew=0.9, zorder=6)
        if k == 3:
            p0, p1, *_ = split_poly(poly, p, d)
            ax.add_patch(MPoly(p0, closed=True, fc=C[0], alpha=0.25, ec='none', zorder=1))
            ax.add_patch(MPoly(p1, closed=True, fc=C[1], alpha=0.25, ec='none', zorder=1))
            ax.plot([P[0], Q[0]], [P[1], Q[1]], color=INK, lw=0.9, zorder=5)
    axs[2].annotate('T junction', xy=P, xytext=(0.55, -0.16), textcoords='axes fraction', fontsize=6.5,
                    arrowprops=dict(arrowstyle='-', lw=0.5, color=MUTED), ha='center')
    return save(fig, 'ch01_anatomy')


def _poisson_lines(n, rng):
    segs = []
    for _ in range(n):
        th = rng.random() * np.pi
        nrm = np.array([-math.sin(th), math.cos(th)]); d = np.array([math.cos(th), math.sin(th)])
        w, lo, _ = width(SQ, th)
        s = lo + rng.random() * w
        p = s * nrm + (np.array([0.5, 0.5]) @ d) * d
        _, _, P, Q, *_ = split_poly(SQ, p, d)
        segs.append((P, Q))
    X = []
    for a in range(n):
        for b in range(a + 1, n):
            P1, Q1 = segs[a]; P2, Q2 = segs[b]
            d1 = Q1 - P1; d2 = Q2 - P2
            den = d1[0] * d2[1] - d1[1] * d2[0]
            if abs(den) < 1e-12:
                continue
            w = P2 - P1
            s = (w[0] * d2[1] - w[1] * d2[0]) / den; u = (w[0] * d1[1] - w[1] * d1[0]) / den
            if 0 < s < 1 and 0 < u < 1:
                X.append(P1 + s * d1)
    return [(P[0], P[1], Q[0], Q[1]) for P, Q in segs], np.array(X)


def _voronoi(n, rng):
    from scipy.spatial import Voronoi
    pts = rng.random((n, 2))
    allp = np.vstack([pts, pts * [-1, 1], pts * [1, -1] + [0, 0], np.c_[2 - pts[:, 0], pts[:, 1]],
                      np.c_[pts[:, 0], 2 - pts[:, 1]]])
    allp[2 * n:3 * n] = np.c_[pts[:, 0], -pts[:, 1]]
    v = Voronoi(allp)
    segs, Y = [], []
    for (a, b), rv in zip(v.ridge_points, v.ridge_vertices):
        if -1 in rv or (a >= n and b >= n):
            continue
        P, Q = v.vertices[rv[0]], v.vertices[rv[1]]
        if all(-1e-9 <= c <= 1 + 1e-9 for c in (*P, *Q)):
            segs.append((P[0], P[1], Q[0], Q[1]))
    for V in v.vertices:
        if 1e-6 < V[0] < 1 - 1e-6 and 1e-6 < V[1] < 1 - 1e-6:
            Y.append(V)
    return segs, np.array(Y)


def _gilbert(n, seed):
    sys.path.insert(0, os.path.join(REPO, 'bio', 'model'))
    import pargrow
    g = pargrow.run(n, 1e9, seed)
    P, D = g['P'], g['D']
    segs = []; Tj = []
    for i in range(len(P)):
        a = P[i] + g['sp'][i] * D[i]; b = P[i] - g['sm'][i] * D[i]
        segs.append((a[0], a[1], b[0], b[1]))
        if g['hitp'][i] >= 0: Tj.append(a)
        if g['hitm'][i] >= 0: Tj.append(b)
    return segs, np.array(Tj)


def _stit(T, seed):
    """Perimeter-weighted selection, isotropic uniformly random line hitting the cell."""
    rng = np.random.default_rng(seed)
    polys = [SQ.copy()]; leaves = [0]; segs = []
    for t in range(T):
        w = np.array([perim(polys[c]) for c in leaves]); k = rng.choice(len(leaves), p=w / w.sum())
        poly = polys[leaves[k]]
        while True:
            th = rng.random() * np.pi
            wd, lo, nrm = width(poly, th)
            if rng.random() * (perim(poly) / 2) < wd:   # direction density ∝ width (mean width = perimeter/pi)
                break
        d = np.array([math.cos(th), math.sin(th)])
        s = lo + rng.random() * wd
        # a point of the line inside the cell: midpoint of its chord
        base = s * nrm; ts = []
        for a_, b_ in zip(poly, np.roll(poly, -1, 0)):
            fa, fb = a_ @ nrm - s, b_ @ nrm - s
            if fa * fb < 0:
                X = a_ + (b_ - a_) * fa / (fa - fb); ts.append((X - base) @ d)
        p = base + 0.5 * (min(ts) + max(ts)) * d
        p0, p1, P, Q, *_ = split_poly(poly, p, d)
        n0 = len(polys); polys += [p0, p1]; leaves[k] = n0; leaves.append(n0 + 1)
        segs.append((P[0], P[1], Q[0], Q[1]))
    return segs


def ch01_reference():
    rng = np.random.default_rng(3)
    fig, axs = figure(1, 5, 1.25)
    pl, X = _poisson_lines(8, rng)
    vs, Y = _voronoi(40, np.random.default_rng(4))
    gs, Tg = _gilbert(40, 5)
    st = _stit(39, 6)
    sr = DV.run(39, 8, 'SR')
    items = [('Poisson lines', pl, 'X'), ('Poisson--Voronoi', vs, 'Y'), ('Gilbert', gs, 'T'),
             ('STIT-like', st, 'T'), ('recursive (SR)', segs_of(sr), 'T')]
    for ax, (name, segs, jt) in zip(axs, items):
        walls(ax, segs, widths=[0.6] * len(segs))
        frame(ax)
        ax.set_title(name, pad=2, fontsize=7.5)
        ax.text(0.5, -0.13, f'{jt} junctions', transform=ax.transAxes, ha='center', fontsize=7, color=MUTED)
    axs[0].plot(X[:, 0], X[:, 1], 'o', ms=1.8, color=C[1], zorder=5)
    axs[1].plot(Y[:, 0], Y[:, 1], 'o', ms=1.8, color=C[1], zorder=5)
    return save(fig, 'ch01_reference')


def ch01_crack():
    fig, axs = figure(1, 2, 2.3)
    a = DV.run(300, 2, 'regular'); b = DV.run(300, 2, 'SR')
    draw_div(axs[0], a, alpha=0.5, wmax=2.0, wmin=0.3); axs[0].set_title('balanced, largest first', pad=3)
    draw_div(axs[1], b, alpha=0.5, wmax=2.0, wmin=0.3); axs[1].set_title('SR', pad=3)
    panel(axs[0], 'A', x=0.0); panel(axs[1], 'B', x=0.0)
    return save(fig, 'ch01_crack')


# ============================================================================ Chapter 2
def ch02_step():
    rng = np.random.default_rng(2)
    poly = np.array([[0.05, 0.1], [0.95, 0.0], [1.1, 0.45], [0.55, 0.78], [0.0, 0.6]])
    A, cen, I2 = DV._moments(poly)
    x = np.array([0.33, 0.30])
    w, V = np.linalg.eigh(I2); ax_ = V[:, 1]
    fig, axs = figure(1, 3, 1.55)
    titles = ['position', 'angle', 'split law']
    for k, ax in enumerate(axs):
        ax.add_patch(MPoly(poly, closed=True, fc='white', ec=INK, lw=1.0)); schematic(ax)
        ax.set_xlim(-0.1, 1.2); ax.set_ylim(-0.12, 0.9); ax.set_title(titles[k], pad=2)
    a = axs[0]
    a.plot(*x, 'o', ms=3, color=C[0]); a.text(x[0] + 0.03, x[1] - 0.09, 'uniform point $x$', fontsize=6.5, color=C[0])
    a.plot(*cen, 'D', ms=3, color=C[1]); a.text(cen[0] + 0.04, cen[1] + 0.03, 'centroid $c$', fontsize=6.5, color=C[1])
    b = axs[1]
    for th, ls, lab, col in [(0.6, '--', 'uniform', C[0]), (0.0, '-.', 'axis-parallel', C[2]),
                             (math.atan2(ax_[1], ax_[0]) + np.pi / 2, '-', r'$\perp$ long axis', C[4])]:
        d = np.array([math.cos(th), math.sin(th)])
        _, _, P, Q, *_ = split_poly(poly, cen, d)
        b.plot([P[0], Q[0]], [P[1], Q[1]], ls=ls, color=col, lw=1.1, label=lab)
    L = np.array([cen - 0.45 * ax_, cen + 0.45 * ax_]); b.plot(L[:, 0], L[:, 1], ':', color=MUTED, lw=0.7)
    b.text(*(cen - 0.62 * ax_), 'long axis', fontsize=6, color=MUTED, ha='center')
    b.legend(loc='lower center', bbox_to_anchor=(0.5, -0.34), ncol=1, fontsize=6.3, handlelength=2.2)
    c = axs[2]
    d = np.array([math.cos(1.2), math.sin(1.2)])
    p0, p1, P, Q, *_ = split_poly(poly, x, d)
    a0 = DV._moments(p0)[0]
    c.add_patch(MPoly(p0, closed=True, fc=C[0], alpha=0.3, ec='none'))
    c.add_patch(MPoly(p1, closed=True, fc=C[1], alpha=0.25, ec='none'))
    c.plot([P[0], Q[0]], [P[1], Q[1]], color=INK, lw=1.1)
    c.text(*DV._moments(p0)[1], rf'$U={a0 / A:.2f}$', ha='center', fontsize=7)
    c.text(*DV._moments(p1)[1], rf'$1-U$', ha='center', fontsize=7)
    return save(fig, 'ch02_step')


def ch02_gallery():
    names = ['SR', 'uniform', 'rect', 'centroid', 'balanced', 'regular']
    fig, axs = figure(2, 3, 3.35)
    for ax, nm in zip(axs.flat, names):
        r = DV.run(400, 3, nm)
        draw_div(ax, r, alpha=0.5, wmax=1.6, wmin=0.22)
        col, mk = RULE[nm]
        ax.set_title(nm, pad=2)
        ax.plot([0.08], [1.1], marker=mk, color=col, ms=4, transform=ax.transAxes, clip_on=False)
    return save(fig, 'ch02_gallery')


def ch02_kappa():
    ks = [0, 0.25, 0.5, 0.75, 1.0]
    fig, axs = figure(1, 5, 1.25)
    for ax, k in zip(axs, ks):
        r = DV.run(300, 4, ('area', 'centroid', ('perpmix', k)))
        draw_div(ax, r, alpha=0.5, wmax=1.3, wmin=0.2)
        ax.set_title(rf'$\kappa={k:g}$', pad=2)
    axs[0].text(0.5, -0.14, 'balanced', transform=axs[0].transAxes, ha='center', fontsize=7, color=MUTED)
    axs[-1].text(0.5, -0.14, 'centroid', transform=axs[-1].transAxes, ha='center', fontsize=7, color=MUTED)
    return save(fig, 'ch02_kappa')


def ch02_split():
    r0 = 1 / TAU ** 2
    Ts = [1, 2, 3, 4, 5, 6, 7, 8]
    rules = [('aligned', ('largest', r0, 'perp')), ('anti-aligned', ('largest', ('avoid', r0, 'low'), 'perp'))]
    fig, axs = figure(2, 8, 1.55)
    for row, (nm, rule) in enumerate(rules):
        r = QD.run(max(Ts), rule)
        for k, T in enumerate(Ts):
            ax = axs[row, k]
            walls(ax, segs_of(r, T - 1), widths=[0.8] * (T - 1)); frame(ax, lw=0.6)
            A, B = r['A'][T - 1], r['B'][T - 1]
            ax.plot([A[0], B[0]], [A[1], B[1]], color=C[1], lw=1.3, zorder=5)
            x0, y0, w, h = r['cellrect'][T - 1]
            fr = r['frac'][T - 1]; alt = 1 - fr
            if r['orient'][T - 1]:
                xa = x0 + alt * w; ax.plot([xa, xa], [y0, y0 + h], ls=(0, (2, 1.5)), color=MUTED, lw=0.7, zorder=4)
            else:
                ya = y0 + alt * h; ax.plot([x0, x0 + w], [ya, ya], ls=(0, (2, 1.5)), color=MUTED, lw=0.7, zorder=4)
            if row == 0:
                ax.set_title(rf'$T={T}$', pad=2, fontsize=7)
        axs[row, 0].text(-0.25, 0.5, nm, transform=axs[row, 0].transAxes, rotation=90, va='center', ha='center', fontsize=7)
    return save(fig, 'ch02_split')


def ch02_variations():
    T = 300
    circ = lambda x, y: math.atan2(y - 0.5, x - 0.5) + np.pi / 2
    runs = [(r'angles $\{0,\pi/2\}$', dict(angle=('set', [0, np.pi / 2]))),
            (r'angles $\{0,\pi/3,2\pi/3\}$', dict(angle=('set', [0, np.pi / 3, 2 * np.pi / 3]))),
            (r'von Mises, $\kappa_{\rm vM}=4$', dict(angle=('vonmises', 4.0))),
            ('circular field', dict(angle=('field', circ))),
            (r'selection $\propto A^0$', dict(select='power', q=0.0)),
            (r'selection $\propto A^2$', dict(select='power', q=2.0))]
    fig, axs = figure(2, 3, 3.35)
    for ax, (nm, kw) in zip(axs.flat, runs):
        r = div(T, seed=5, **kw)
        draw_div(ax, r, alpha=0.5, wmax=1.5, wmin=0.22)
        ax.set_title(nm, pad=2)
    return save(fig, 'ch02_variations')


def ch02_thickness():
    r = DV.run(400, 9, 'SR')
    fig, axs = figure(1, 3, 1.75)
    lam0 = 0.012
    for ax, a in zip(axs, [0.0, 0.5, 1.0]):
        lam = lam0 * (np.arange(400) + 1.0) ** (-a)
        pts_per_unit = 72 * W / 3 * 0.9     # approximate print scale: axes ~ W/3 inches per unit
        walls(ax, segs_of(r), widths=np.maximum(lam * pts_per_unit * (1 if a > 0 else 0.35), 0.08))
        frame(ax); ax.set_title(rf'$\alpha={a:g}$', pad=2)
    return save(fig, 'ch02_thickness')


# ============================================================================ Chapter 3
def ch03_uniform():
    poly = np.array([[0.0, 0.0], [0.9, 0.05], [1.15, 0.55], [0.6, 0.95], [0.05, 0.7]])
    A = DV._moments(poly)[0]
    th = 0.35
    d = np.array([math.cos(th), math.sin(th)]); nrm = np.array([-d[1], d[0]])
    pr = poly @ nrm; s = np.linspace(pr.min(), pr.max(), 401)
    Vm = np.array([halfplane_area(poly, nrm, si) for si in s])     # V_-(s)
    big = big_runs()
    fig, axs = figure(1, 3, 1.75)
    a = axs[0]; schematic(a)
    x = np.array([0.45, 0.42]); s0 = x @ nrm
    p0, p1, P, Q, *_ = split_poly(poly, x, d)
    c0 = DV._moments(p0)[1] @ nrm
    low = p0 if c0 < s0 else p1
    a.add_patch(MPoly(poly, closed=True, fc='white', ec=INK, lw=1.0))
    a.add_patch(MPoly(low, closed=True, fc=C[0], alpha=0.3, ec='none'))
    a.plot([P[0], Q[0]], [P[1], Q[1]], color=INK, lw=1.0); a.plot(*x, 'o', ms=3, color=C[1])
    o = np.array([1.35, -0.05]); a.annotate('', xy=o + 0.45 * nrm, xytext=o, arrowprops=dict(arrowstyle='->', lw=0.7, color=MUTED))
    a.text(*(o + 0.5 * nrm), r'$\nu$', fontsize=8, color=MUTED)
    a.text(0.25, 0.18, r'$V_-=UV_K$', fontsize=7)
    a.set_xlim(-0.1, 1.6); a.set_ylim(-0.15, 1.05); panel(a, 'A', x=0.0)
    b = axs[1]
    dens = np.gradient(Vm, s) / A
    b.plot(s - s.min(), dens, color=C[0], label=r'$a(s)/V_K$')
    b.plot(s - s.min(), Vm / A, color=C[1], ls='--', label=r'$F(s)=V_-/V_K$')
    b.axvline(s0 - s.min(), color=MUTED, lw=0.6, ls=':')
    b.set_xlabel(r'offset $s$ along $\nu$'); b.set_ylim(0, 2.3); b.legend(loc='upper right', fontsize=6.3)
    panel(b, 'B')
    c = axs[2]
    for nm, ls in [('SR', '-'), ('centroid', '--')]:
        col, mk = RULE[nm]
        h, e = np.histogram(big[nm]['frac'], bins=25, range=(0, 1), density=True)
        c.step(e[:-1], h, where='post', color=col, ls=ls, lw=1.0, label=nm)
    c.axhline(1, color=MUTED, lw=0.6, ls=':')
    c.set_xlabel(r'split fraction $U$'); c.set_ylabel('density'); c.set_ylim(0, 10)
    c.legend(loc='upper left', fontsize=6.5); panel(c, 'C')
    return save(fig, 'ch03_uniform')


def ch03_linkage():
    r = div(6, seed=12)
    polys, leaves = r['polys'], r['leaves']
    # intervals and keys
    iv = {0: (0.0, 1.0)}; keys = []
    for t in range(6):
        c = r['parent'][t]; lo, hi = iv[c]; u = lo + r['frac'][t] * (hi - lo)
        iv[r['child'][t][0]] = (lo, u); iv[r['child'][t][1]] = (u, hi); keys.append((u, t + 1))
    order = sorted(leaves, key=lambda c: iv[c][0])
    lab = {c: 'abcdefg'[k] for k, c in enumerate(order)}
    cols = C + [LIGHT]
    fig = plt.figure(figsize=(W, 1.85), layout='constrained')
    gs = fig.add_gridspec(1, 3, width_ratios=[1, 1.25, 1.1])
    a = fig.add_subplot(gs[0]); b = fig.add_subplot(gs[1]); c = fig.add_subplot(gs[2])
    for k, cc in enumerate(order):
        a.add_patch(MPoly(polys[cc], closed=True, fc=cols[k], alpha=0.35, ec='none'))
        a.text(*DV._moments(polys[cc])[1], lab[cc], ha='center', va='center', fontsize=7)
    walls(a, segs_of(r), widths=[1.4, 1.2, 1.0, 0.9, 0.8, 0.7]); frame(a)
    for t in range(6):
        m = 0.5 * (r['A'][t] + r['B'][t]); a.text(*m, str(t + 1), fontsize=5.5, color=C[1], ha='center', va='bottom')
    panel(a, 'A', x=0.0)
    for k, cc in enumerate(order):
        lo, hi = iv[cc]
        b.add_patch(plt.Rectangle((lo, 0), hi - lo, 1, fc=cols[k], alpha=0.35, ec='white', lw=1.0))
        b.text((lo + hi) / 2, 0.5, lab[cc], ha='center', va='center', fontsize=7)
    for u, t in keys:
        b.plot([u, u], [0, 1.18], color=C[1], lw=0.7); b.text(u, 1.22, str(t), fontsize=6, color=C[1], ha='center')
    b.set_xlim(0, 1); b.set_ylim(-0.6, 1.6); b.set_yticks([]); b.spines['left'].set_visible(False)
    b.set_xlabel('position on $[0,1]$'); panel(b, 'B', x=-0.02)
    # BST of the keys in insertion order; x = in-order rank, y = -depth
    schematic(c)
    par = {}; dep = {}; ks = dict((t, u) for u, t in keys)
    for u, t in keys:
        if t == 1:
            dep[t] = 0; par[t] = None; continue
        cur = 1
        while True:
            side = 'L' if u < ks[cur] else 'R'
            nxt_ = [k for k in par if par[k] == (cur, side)]
            if not nxt_:
                par[t] = (cur, side); dep[t] = dep[cur] + 1; break
            cur = nxt_[0]
    rank = {t: k for k, (u, t) in enumerate(sorted(keys))}
    pos = {t: (rank[t] / 5.0, -dep[t]) for t in par}
    for t, pr_ in par.items():
        if pr_:
            (x0, y0), (x1, y1) = pos[pr_[0]], pos[t]; c.plot([x0, x1], [y0, y1], color=MUTED, lw=0.7, zorder=1)
    for t, (x, y) in pos.items():
        c.plot(x, y, 'o', ms=9, mfc='white', mec=C[1], mew=0.9, zorder=2)
        c.text(x, y, str(t), ha='center', va='center', fontsize=6.5, zorder=3)
    # leaves (cells) as small labels under the free slots
    c.set_xlim(-0.12, 1.12); c.set_ylim(-max(dep.values()) - 0.7, 0.7)
    c.text(0.5, 1.0, 'binary search tree', transform=c.transAxes, ha='center', fontsize=7.5); panel(c, 'C', x=0.0)
    return save(fig, 'ch03_linkage')


def ch03_arealaw():
    """Label fig:bst: (A) area law, (B) depth mean and variance, (C) host-age law (used in Ch. 5)."""
    big = big_runs()
    fig, axs = figure(1, 3, 1.8)
    a = axs[0]; x = np.linspace(0, 6, 100)
    for nm, ls in [('SR', '-'), ('uniform', '--'), ('centroid', '-.')]:
        col, mk = RULE[nm]; la = np.sort(big[nm]['leaf_area'] * len(big[nm]['leaf_area']))
        cc = 1 - np.arange(len(la)) / len(la)
        a.semilogy(la, cc, color=col, ls=ls, label=nm)
    a.semilogy(x, np.exp(-x), color=MUTED, lw=0.7, ls=':', label=r'$e^{-x}$')
    a.set_xlim(0, 6); a.set_ylim(1e-3, 1.1); a.set_xlabel(r'$x=(T+1)A$'); a.set_ylabel(r'$\mathbb{P}((T+1)A>x)$')
    a.legend(fontsize=6.3, loc='lower left'); panel(a, 'A')
    d = big['SR']['cut_depth']
    edges = np.unique(np.round(np.logspace(0.5, np.log10(len(d)), 16)).astype(int))
    lt, mu, var = [], [], []
    for lo, hi in zip(edges[:-1], edges[1:]):
        sel = d[lo - 1:hi - 1]
        if len(sel) > 3:
            lt.append(np.log(np.sqrt(lo * hi))); mu.append(sel.mean()); var.append(sel.var())
    lt = np.array(lt); b = axs[1]; col, mk = RULE['SR']
    b.plot(lt, mu, 'o', color=col, ms=3.2, label='mean')
    b.plot(lt, var, 's', color=C[1], mfc='white', ms=3.2, label='variance')
    b.plot(lt, 2 * lt - 2 * 0.5772 - 0.0, color=MUTED, ls='--', lw=0.8, label=r'$2\ln t$ (shifted)')
    b.set_xlabel(r'$\ln t$'); b.set_ylabel('depth of cut $t$'); b.legend(fontsize=6.3, loc='upper left'); panel(b, 'B')
    r = DV.run(20000, 1, 'SR'); t = np.arange(1, 20001)
    h = np.r_[r['hostA'], r['hostB']] + 1; tt = np.r_[t, t]
    ok = (h >= 1) & (tt > 2000)
    xs = np.log(tt[ok] / h[ok]); c = axs[2]
    hh, e = np.histogram(xs, bins=40, range=(0, 12), density=True)
    c.semilogy(0.5 * (e[1:] + e[:-1]), hh, 'o', color=col, ms=3, label='SR, $t>2000$')
    xx = np.linspace(0, 12, 100); c.semilogy(xx, 0.5 * np.exp(-xx / 2), color=MUTED, ls='--', lw=0.8, label=r'$\frac{1}{2}e^{-x/2}$')
    c.set_xlabel(r'$x=\ln(t/h)$'); c.set_ylabel('density'); c.set_ylim(1e-3, 1); c.legend(fontsize=6.3); panel(c, 'C')
    print('mean ln(t/h)', xs.mean(), 'moments', [np.mean((h[ok] / tt[ok]) ** a_) for a_ in (0.25, 0.5, 1)])
    return save(fig, 'ch03_arealaw')


def ch03_equal():
    big = big_runs()
    fig = plt.figure(figsize=(W, 3.6), layout='constrained')
    gs = fig.add_gridspec(2, 2, height_ratios=[1.1, 1])
    for k, nm in enumerate(['SR', 'uniform']):
        ax = fig.add_subplot(gs[0, k]); r = DV.run(500, 13, nm)
        draw_div(ax, r, alpha=0.5, wmax=1.5, wmin=0.2)
        ax.set_title('area-weighted (SR)' if nm == 'SR' else 'equally likely (uniform)', pad=2)
        panel(ax, 'AB'[k], x=0.0)
    a = fig.add_subplot(gs[1, 0]); b = fig.add_subplot(gs[1, 1])
    for nm, ls in [('SR', '-'), ('uniform', '--')]:
        col, mk = RULE[nm]
        dd = big[nm]['leaf_depth']; bins = np.arange(dd.min(), dd.max() + 2) - 0.5
        h, e = np.histogram(dd, bins=bins, density=True)
        a.step(e[:-1] + 0.5, h, where='mid', color=col, ls=ls, label=nm)
        la = np.log10(big[nm]['leaf_area'] * len(big[nm]['leaf_area']))
        h, e = np.histogram(la, bins=60, range=(-9, 1.5), density=True)
        b.step(e[:-1], h, where='post', color=col, ls=ls, label=nm)
    a.set_xlabel('depth of a cell'); a.set_ylabel('fraction of cells'); a.legend(fontsize=6.5); panel(a, 'C')
    b.set_xlabel(r'$\log_{10}[(T+1)A]$'); b.set_ylabel('density'); b.legend(fontsize=6.5, loc='upper left'); panel(b, 'D')
    return save(fig, 'ch03_equal')


def ch03_centroid():
    big = big_runs()
    fig, axs = figure(1, 2, 1.85)
    a = axs[0]; schematic(a)
    tri = np.array([[0, 0], [1, 0], [0.5, 0.866]]); cen = tri.mean(0)
    a.add_patch(MPoly(tri, closed=True, fc='white', ec=INK, lw=1.0))
    y = cen[1]; xl = y / 0.866 * 0.5; xr = 1 - xl
    top = np.array([[xl, y], [xr, y], [0.5, 0.866]])
    a.add_patch(MPoly(top, closed=True, fc=C[0], alpha=0.3, ec='none'))
    a.plot([xl, xr], [y, y], color=INK, lw=1.0); a.plot(*cen, 'D', ms=3, color=C[1])
    a.text(0.5, 0.42, '4/9', ha='center', fontsize=7.5); a.text(0.5, 0.12, '5/9', ha='center', fontsize=7.5)
    a.set_xlim(-0.1, 1.1); a.set_ylim(-0.1, 0.95); panel(a, 'A', x=0.0)
    b = axs[1]
    for nm, ls in [('SR', '-'), ('centroid', '--'), ('balanced', '-.')]:
        col, mk = RULE[nm]; f = np.minimum(big[nm]['frac'], 1 - big[nm]['frac'])
        h, e = np.histogram(f, bins=50, range=(0, 0.5), density=True)
        b.step(e[:-1], h, where='post', color=col, ls=ls, label=nm)
    b.axvline(4 / 9, color=MUTED, lw=0.7, ls=':'); b.text(4 / 9 - 0.01, 30, r'$4/9$', ha='right', fontsize=7, color=MUTED)
    b.set_yscale('log'); b.set_ylim(0.5, 100)
    b.set_xlabel(r'smaller-daughter fraction $f$'); b.set_ylabel('density'); b.legend(fontsize=6.5, loc='upper left')
    panel(b, 'B')
    return save(fig, 'ch03_centroid')


def ch03_largest():
    rg = QD.run(1000, ('largest', 1 / TAU ** 2, 'perp'))
    big = big_runs()
    fig, axs = figure(1, 2, 1.7)
    for ax, (nm, a) in zip(axs, [('golden, largest first', rg['leaf_area']), ('SR', big['SR']['leaf_area'])]):
        x = a / a.max()
        h, e = np.histogram(np.log10(x), bins=120, range=(-4, 0))
        ax.bar(e[:-1], h / h.sum(), width=3 * (e[1] - e[0]), color=C[0] if 'golden' in nm else RULE['SR'][0], lw=0)
        ax.set_xlabel(r'$\log_{10}(A/A_{\max})$'); ax.set_title(nm, pad=2)
        if 'golden' in nm:
            ax.axvline(np.log10(1 / TAU ** 2), color=MUTED, lw=0.7, ls=':')
            ax.text(np.log10(1 / TAU ** 2) - 0.05, ax.get_ylim()[1] * 0.85, r'$r_{\min}$', ha='right', fontsize=7, color=MUTED)
    axs[0].set_ylabel('fraction of cells'); panel(axs[0], 'A'); panel(axs[1], 'B')
    return save(fig, 'ch03_largest')


# ============================================================================ Chapter 4
def ch04_corners():
    fig, axs = figure(1, 2, 1.75)
    # mother pentagon (left), neighbour quadrilateral (right) sharing side v2-v3
    M = np.array([[0, 0], [1, 0], [1.2, 0.6], [0.6, 1.0], [-0.05, 0.6]])
    Nb = np.array([[1, 0], [1.9, 0.0], [1.9, 0.9], [1.2, 0.6]])
    P = np.array([0.0125, 0.3]); Q = 0.5 * (M[1] + M[2])
    for k, ax in enumerate(axs):
        schematic(ax)
        ax.add_patch(MPoly(M, closed=True, fc='white', ec=INK, lw=1.0))
        ax.add_patch(MPoly(Nb, closed=True, fc=LIGHT, ec=INK, lw=1.0, alpha=0.8))
        ax.plot([P[0], Q[0]], [P[1], Q[1]], color=C[1], lw=1.4)
        ax.text(0.45, 0.62, '$n_1=5$', fontsize=7, ha='center'); ax.text(0.6, 0.12, '$n_2=4$', fontsize=7, ha='center')
        ax.set_xlim(-0.2, 2.0); ax.set_ylim(-0.15, 1.12)
        for X in (P, Q):
            ax.plot(*X, 'o', ms=3.2, mfc='white', mec=C[1], mew=0.9, zorder=5)
    axs[0].text(1.55, 0.38, '$n=4$\nunchanged', fontsize=6.5, ha='center')
    axs[0].set_title('T junctions (recursive division)', pad=2)
    axs[0].text(0.55, -0.12, '$n_1+n_2=n+4$', fontsize=7, ha='center')
    axs[1].text(1.55, 0.38, '$n=5$\ngains a corner', fontsize=6.5, ha='center')
    axs[1].set_title('side to side (epithelium)', pad=2)
    axs[1].annotate('', xy=Q + [0.02, 0.0], xytext=Q + [0.25, -0.15], arrowprops=dict(arrowstyle='->', lw=0.6, color=MUTED))
    axs[1].text(0.55, -0.12, 'neighbours gain corners', fontsize=7, ha='center')
    panel(axs[0], 'A', x=0.0); panel(axs[1], 'B', x=0.0)
    return save(fig, 'ch04_corners')


def ch04_polyhedron():
    from mpl_toolkits.mplot3d.art3d import Poly3DCollection
    path = os.path.join(REPO, 'd3', 'results', 'cells.txt')
    rows = [list(map(float, l.split(':')[1].split())) for l in open(path) if 'interior m=3..11' in l]
    fr = np.mean(rows, axis=0)[:7]
    fig = plt.figure(figsize=(W, 1.95), layout='constrained')
    gs = fig.add_gridspec(1, 3, width_ratios=[1, 1, 1.15])
    V = np.array([[x, y, z] for x in (0, 1) for y in (0, 1) for z in (0, 1)], float)
    E = [(a, b) for a in range(8) for b in range(a + 1, 8) if np.abs(V[a] - V[b]).sum() == 1]
    for k, (nrm, off, m) in enumerate([((1, 1, 1), 0.7, 3), ((1, 1, 1), 1.5, 6)]):
        ax = fig.add_subplot(gs[k], projection='3d'); ax.set_axis_off()
        for a, b in E:
            ax.plot(*zip(V[a], V[b]), color=INK, lw=0.7)
        n_ = np.array(nrm, float); pts = []
        for a, b in E:
            fa, fb = V[a] @ n_ - off, V[b] @ n_ - off
            if fa * fb < 0:
                pts.append(V[a] + (V[b] - V[a]) * fa / (fa - fb))
        pts = np.array(pts); c = pts.mean(0)
        u = pts[0] - c; u /= np.linalg.norm(u); v = np.cross(n_ / np.linalg.norm(n_), u)
        pts = pts[np.argsort(np.arctan2((pts - c) @ v, (pts - c) @ u))]
        ax.add_collection3d(Poly3DCollection([pts], facecolor=C[1], alpha=0.35, edgecolor=C[1], lw=0.9))
        ax.set_title(f'plane crosses $m={len(pts)}$ faces', pad=0, fontsize=7.5)
        ax.text2D(0.02, 0.98, 'AB'[k], transform=ax.transAxes, fontweight='bold', fontsize=9, va='top')
        ax.view_init(elev=28, azim=35); ax.set_box_aspect((1, 1, 1))
    b = fig.add_subplot(gs[2])
    ms = np.arange(3, 10)
    b.bar(ms, fr, color=C[1], width=0.7, lw=0)
    b.set_xlabel('faces crossed $m$'); b.set_ylabel('fraction of cuts'); b.set_xticks(ms)
    b.text(0.97, 0.92, r'$\bar m=4.58$', transform=b.transAxes, ha='right', fontsize=7)
    panel(b, 'C')
    return save(fig, 'ch04_polyhedron')


def ch04_cornercut():
    big = big_runs()
    fig, axs = figure(1, 2, 1.95)
    a = axs[0]; schematic(a)
    ph = 0.42; nrm = np.array([-math.sin(ph), math.cos(ph)]); d = np.array([math.cos(ph), math.sin(ph)])
    pr = SQ @ nrm; o = np.argsort(pr)
    a.add_patch(MPoly(SQ, closed=True, fc='white', ec=INK, lw=1.0))
    lo = clip_poly(SQ, nrm, pr[o[1]]); hi = clip_poly(SQ, -nrm, -pr[o[-2]])
    a.add_patch(MPoly(lo, closed=True, fc=C[0], alpha=0.3, ec='none'))
    a.add_patch(MPoly(hi, closed=True, fc=C[1], alpha=0.3, ec='none'))
    for k2 in (o[1], o[-2]):
        L = np.array([SQ[k2] - 1.1 * d, SQ[k2] + 1.1 * d]); a.plot(L[:, 0], L[:, 1], ':', color=MUTED, lw=0.6)
    _, _, P1, Q1, *_ = split_poly(SQ, lo.mean(0), d)
    a.plot([P1[0], Q1[0]], [P1[1], Q1[1]], color=INK, lw=1.0)
    on = np.array([1.22, 0.05]); a.annotate('', xy=on + 0.35 * nrm, xytext=on, arrowprops=dict(arrowstyle='->', lw=0.6, color=MUTED))
    a.text(*(on + 0.4 * nrm), r'normal at $\phi$', fontsize=6, color=MUTED, ha='center')
    a.text(*(lo.mean(0) + [0.05, -0.02]), r'$A_{\rm lo}$', fontsize=7, color=INK); a.text(*(hi.mean(0) + [-0.05, 0.0]), r'$A_{\rm hi}$', fontsize=7, color=INK, ha='right')
    a.set_xlim(-0.35, 1.35); a.set_ylim(-0.3, 1.3); panel(a, 'A', x=0.0)
    b = axs[1]
    cn, cf = big['SR']['cn'], big['SR']['cf']
    ns = np.arange(3, 8); meas = [cf[cn == n].mean() if (cn == n).sum() > 50 else np.nan for n in ns]
    reg = [pcorner_formula(regular(n)) for n in ns]
    col, mk = RULE['SR']
    b.plot(ns, meas, mk, color=col, ms=4, label='SR cells, measured')
    b.plot(ns, reg, 's--', color=C[1], mfc='white', ms=3.5, lw=0.9, label='regular $n$-gon, Eq. (4.5)')
    b.axhline(2 * np.log(2) / np.pi, color=MUTED, lw=0.6, ls=':')
    b.text(7.1, 2 * np.log(2) / np.pi + 0.02, r'square $2\ln2/\pi$', fontsize=6.3, color=MUTED, ha='right')
    b.set_xlabel('corner number $n$ of the cut cell'); b.set_ylabel('corner-cut probability')
    b.set_xticks(ns); b.set_ylim(0, 1.08); b.legend(fontsize=6.3, loc='upper right'); panel(b, 'B')
    print('regular P_corner', dict(zip(ns, np.round(reg, 4))), 'measured', dict(zip(ns, np.round(meas, 3))),
          'overall', cf.mean())
    return save(fig, 'ch04_cornercut')


def ch04_pn():
    big = big_runs()
    names = ['SR', 'uniform', 'centroid', 'balanced', 'regular']
    fig, axs = figure(1, 1, 1.85)
    ns = np.arange(3, 7); wbar = 0.15
    for k, nm in enumerate(names):
        col, mk = RULE[nm]; s = big[nm]['nside']
        fr = [(s == n).mean() for n in ns]
        axs.bar(ns + (k - 2) * wbar, fr, width=wbar, color=col, lw=0, label=nm,
                hatch=['', '////', '....', 'xxxx', '\\\\\\\\'][k], edgecolor='white')
        print(nm, 'P(n) n=3..8', np.round(fr, 3), 'mean', s.mean())
    axs.set_xlabel('corner number $n$'); axs.set_ylabel('fraction of cells'); axs.set_xticks(ns)
    axs.legend(fontsize=6.5, ncol=5, loc='lower center', bbox_to_anchor=(0.5, 1.0)); axs.set_ylim(0, 1)
    return save(fig, 'ch04_pn')


ALL = [ch01_snapshots, ch01_anatomy, ch01_reference, ch01_crack,
       ch02_step, ch02_gallery, ch02_kappa, ch02_split, ch02_variations, ch02_thickness,
       ch03_uniform, ch03_linkage, ch03_arealaw, ch03_equal, ch03_centroid, ch03_largest,
       ch04_corners, ch04_polyhedron, ch04_cornercut, ch04_pn]

if __name__ == '__main__':
    want = sys.argv[1:]
    for f in ALL:
        if not want or f.__name__ in want:
            print(f.__name__, f())
