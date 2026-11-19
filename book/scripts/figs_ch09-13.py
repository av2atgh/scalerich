"""Figures for Part II (Chapters 9-13), drawn at the book measure.

Run:  bio/.venv/bin/python book/scripts/figs_ch09-13.py [name ...]   (no name = all)
Each function writes book/figs/<name>.pdf.  Data: cached results of the scalerich workstreams
(figs/cache_main.npz, lng/results/*, beyond/results/net_asym_T20000.json, net_fig.json,
bio/results/percell.txt) or fresh runs of the repository engines (beyond/divisions.py,
lng/srcells.py, classes/qdiv.py) at small T, seeded, a few seconds each.
"""
import os, sys, math, json, csv
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from bookstyle import *                          # noqa: F401,F403
import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection
from matplotlib.patches import Polygon, FancyArrowPatch

for sub in ('beyond', 'beyond/network', 'lng', 'rg', 'classes'):
    sys.path.insert(0, os.path.join(REPO, sub))

RES = os.path.join(REPO, 'lng', 'results')
BRES = os.path.join(REPO, 'beyond', 'results')
RULES6 = ['SR', 'uniform', 'rect', 'centroid', 'balanced', 'regular']
SQ = np.array([[0, 0], [1, 0], [1, 1], [0, 1], [0, 0]])


# ------------------------------------------------------------------ helpers
def division(T, seed, rule='SR'):
    import divisions
    return divisions.run(T, seed, rule)


def frame(ax, lw=1.4, color=INK):
    ax.plot(SQ[:, 0], SQ[:, 1], color=color, lw=lw, solid_joinstyle='miter', zorder=3)


def thick(T, w0=1.7, w1=0.35, alpha=0.5):
    t = np.arange(1, T + 1)
    return w1 + (w0 - w1) * (t ** -alpha - T ** -alpha) / (1 - T ** -alpha)


def draw_division(ax, g, widths=None, color=INK, z=2):
    T = g['T']
    segs = [[tuple(g['A'][t]), tuple(g['B'][t])] for t in range(T)]
    w = thick(T) if widths is None else widths
    ax.add_collection(LineCollection(segs, linewidths=w, colors=color, capstyle='butt', zorder=z))
    frame(ax, lw=1.8 if widths is None else 1.2, color=color)
    schematic(ax)
    ax.set_xlim(-0.02, 1.02); ax.set_ylim(-0.02, 1.02)


def contact_edges(g):
    E = []
    for t in range(g['T']):
        for h in (g['hostA'][t], g['hostB'][t]):
            if h >= 0:
                E.append((t, int(h)))
    return E


def degrees(g):
    k = np.zeros(g['T'], int)
    for a, b in contact_edges(g):
        k[a] += 1; k[b] += 1
    return k


def point_in_poly(p, P):
    x, y = p; inside = False; n = len(P)
    for i in range(n):
        x0, y0 = P[i]; x1, y1 = P[(i + 1) % n]
        if (y0 > y) != (y1 > y) and x < x0 + (y - y0) * (x1 - x0) / (y1 - y0):
            inside = not inside
    return inside


def cell_tree(g):
    """Parent cut and side of every cut and every leaf, from the cut cells (exact for convex cells)."""
    T = g['T']
    def side(t, p):
        a, b = g['A'][t], g['B'][t]; d = b - a
        return 0 if (d[0] * (p[1] - a[1]) - d[1] * (p[0] - a[0])) > 0 else 1
    def locate(p, upto):
        par, s = -1, 0
        for t in range(upto):
            if point_in_poly(p, g['cell'][t]):
                par, s = t, side(t, p)
        return par, s
    cut_par = [locate(g['cell'][t].mean(0), t) for t in range(T)]
    leaf_par = [locate(P.mean(0), T) for P in g['leaf_polys']]
    return cut_par, leaf_par


# ------------------------------------------------------------------ Chapter 9
def ch09_three_graphs():
    """One small SR division drawn as division, cell tree, contact network and frame graph."""
    import srtree
    T, seed = 12, 26
    g = division(T, seed)
    cut_par, leaf_par = cell_tree(g)
    k = degrees(g)
    fig, axs = figure(2, 2, h=4.55)
    shade = ['#f1f1ee', '#e3e3df']
    # (A) division, walls numbered by birth, cells lettered
    ax = axs[0, 0]
    letters = 'abcdefghijklmnopqrstuvwxyz'
    for i, P in enumerate(g['leaf_polys']):
        ax.add_patch(Polygon(P, closed=True, fc=shade[i % 2], ec='none', zorder=0))
        c = P.mean(0); ax.text(c[0], c[1], letters[i], fontsize=7, style='italic', color=MUTED,
                               ha='center', va='center', zorder=4)
    draw_division(ax, g, widths=thick(T, 2.0, 0.6))
    for t in range(T):
        m = 0.5 * (g['A'][t] + g['B'][t]); d = g['B'][t] - g['A'][t]; d /= np.linalg.norm(d)
        off = np.array([-d[1], d[0]]) * 0.028
        ax.text(*(m + off), str(t + 1), fontsize=7, fontweight='bold', color=C[0], ha='center',
                va='center', zorder=5, bbox=dict(fc='white', ec='none', pad=0.4, alpha=0.85))
    ax.set_title('division: walls numbered by birth', fontsize=8, pad=3)
    panel(ax, 'A', x=-0.02)
    # (B) cell tree
    ax = axs[0, 1]
    children = {t: [None, None] for t in range(-1, T)}
    for t, (p, s) in enumerate(cut_par):
        children[p][s] = ('cut', t)
    for i, (p, s) in enumerate(leaf_par):
        children[p][s] = ('leaf', i)
    root = children[-1][0] or children[-1][1]
    xs, ys, pos, xc = {}, {}, {}, [0]
    def lay(node, dep):
        kind, i = node
        if kind == 'leaf':
            pos[node] = (xc[0], -dep); xc[0] += 1; return
        for ch in children[i]:
            lay(ch, dep + 1)
        a, b = pos[children[i][0]], pos[children[i][1]]
        pos[node] = ((a[0] + b[0]) / 2, -dep)
    lay(root, 0)
    for node, (x, y) in pos.items():
        if node[0] == 'cut':
            for ch in children[node[1]]:
                x1, y1 = pos[ch]
                ax.plot([x, x1], [y, y1], color=MUTED, lw=0.7, zorder=1)
    for node, (x, y) in pos.items():
        if node[0] == 'cut':
            ax.scatter(x, y, s=95, color=C[0], zorder=2, edgecolor='white', linewidth=0.6)
            ax.text(x, y, str(node[1] + 1), color='white', fontsize=6.5, fontweight='bold',
                    ha='center', va='center', zorder=3)
        else:
            ax.scatter(x, y, s=55, marker='s', color=shade[node[1] % 2], edgecolor=INK,
                       linewidth=0.5, zorder=2)
            ax.text(x, y - 0.55, letters[node[1]], fontsize=7, style='italic', color=MUTED,
                    ha='center', va='top')
    ax.set_xlim(-0.8, T + 0.8); ax.set_ylim(min(y for _, y in pos.values()) - 1.3, 0.7)
    ax.axis('off')
    ax.set_title('cell tree: cuts (circles) and cells (squares)', fontsize=8, pad=3)
    panel(ax, 'B', x=-0.02)
    # (C) contact network on the faint division
    ax = axs[1, 0]
    draw_division(ax, g, widths=np.full(T, 0.6), color=LIGHT)
    mid = 0.5 * (g['A'] + g['B'])
    for a, b in contact_edges(g):
        ar = FancyArrowPatch(mid[a], mid[b], arrowstyle='-|>', mutation_scale=7, lw=0.8,
                             color=C[1], shrinkA=6, shrinkB=6, zorder=3)
        ax.add_patch(ar)
    for t in range(T):
        ax.scatter(*mid[t], s=20 + 22 * k[t], color=C[0], edgecolor='white', linewidth=0.6, zorder=4)
        ax.text(*mid[t], str(t + 1), fontsize=6, color='white', fontweight='bold', ha='center',
                va='center', zorder=5)
    ax.set_title('contact network: stem $\\rightarrow$ host', fontsize=8, pad=3)
    panel(ax, 'C', x=-0.02)
    # (D) frame graph
    ax = axs[1, 1]
    nodes, seg, sl, bn = srtree.network(g)
    tones = ['#222222', '#9a9a96']
    for s_, (u, v) in enumerate(seg):
        same = [j for j in range(s_) if sl[j] == sl[s_]]
        ax.plot(*zip(nodes[u], nodes[v]), color=tones[len(same) % 2], lw=1.6, solid_capstyle='butt',
                zorder=2)
    frame(ax, lw=0.8, color=LIGHT)
    ax.scatter(nodes[:, 0], nodes[:, 1], s=14, color=C[1], edgecolor='white', linewidth=0.5, zorder=4)
    schematic(ax); ax.set_xlim(-0.02, 1.02); ax.set_ylim(-0.02, 1.02)
    nint = int((np.array(g['hostA']) >= 0).sum() + (np.array(g['hostB']) >= 0).sum())
    ax.set_title(f'frame graph: {len(nodes)} junctions, {len(seg)} spans', fontsize=8, pad=3)
    panel(ax, 'D', x=-0.02)
    save(fig, 'ch09_three_graphs')
    return dict(T=T, junctions=len(nodes), spans=len(seg), interior_ends=nint, degrees=k.tolist())


def ch09_large():
    """A large SR division with its contact network on top."""
    T, seed = 400, 3
    g = division(T, seed)
    k = degrees(g)
    fig, axs = figure(1, 2, h=2.35)
    draw_division(axs[0], g)
    axs[0].set_title(f'SR division, $T={T}$, width $\\propto t^{{-1/2}}$', fontsize=8, pad=3)
    panel(axs[0], 'A', x=-0.02)
    ax = axs[1]
    draw_division(ax, g, widths=np.full(T, 0.4), color=LIGHT)
    mid = 0.5 * (g['A'] + g['B'])
    E = contact_edges(g)
    ax.add_collection(LineCollection([[mid[a], mid[b]] for a, b in E], linewidths=0.45, colors=C[0],
                                     alpha=0.8, zorder=3))
    o = np.argsort(k)
    ax.scatter(mid[o, 0], mid[o, 1], s=1.5 + 1.6 * k[o], color=C[0], edgecolor='white',
               linewidth=0.3, zorder=4)
    ax.set_title('its contact network, node area $\\propto k$', fontsize=8, pad=3)
    panel(ax, 'B', x=-0.02)
    save(fig, 'ch09_large')
    return dict(T=T, kmax=int(k.max()), meank=float(k.mean()))


def ch09_incidences():
    """One wall: the cells it borders, the stems that end on it, and its spans."""
    import srtree
    T, seed = 70, 11
    g = division(T, seed)
    k = degrees(g)
    # choose an interior wall of large degree born early
    cand = [t for t in range(T) if g['hostA'][t] >= 0 and g['hostB'][t] >= 0]
    w = max(cand, key=lambda t: (k[t], -t))
    stems = [t for t in range(T) if w in (g['hostA'][t], g['hostB'][t])]
    # cells bordering w: leaves with a side on w (side-label test via geometry: edge on the segment)
    a, b = g['A'][w], g['B'][w]; d = b - a; L = np.linalg.norm(d); u = d / L; nrm = np.array([-u[1], u[0]])
    border = []
    for i, P in enumerate(g['leaf_polys']):
        n = len(P)
        for j in range(n):
            p, q = P[j], P[(j + 1) % n]
            if abs((p - a) @ nrm) < 1e-9 and abs((q - a) @ nrm) < 1e-9:
                sp, sq = (p - a) @ u, (q - a) @ u
                if min(sp, sq) > -1e-9 and max(sp, sq) < L + 1e-9 and abs(sp - sq) > 1e-9:
                    border.append(i); break
    fig, axs = figure(1, 2, h=2.45)
    ax = axs[0]
    for i in border:
        ax.add_patch(Polygon(g['leaf_polys'][i], closed=True, fc=C[3], alpha=0.28, ec='none', zorder=0))
    wid = np.full(T, 0.45); wid[w] = 2.2
    cols = [MUTED] * T
    segs = [[tuple(g['A'][t]), tuple(g['B'][t])] for t in range(T)]
    ax.add_collection(LineCollection(segs, linewidths=wid, colors=[INK if t == w else (C[1] if t in stems else MUTED)
                                                                   for t in range(T)], zorder=2))
    frame(ax, lw=1.0, color=MUTED); schematic(ax); ax.set_xlim(-0.02, 1.02); ax.set_ylim(-0.02, 1.02)
    ax.set_title(f'wall with $k={k[w]}$: {len(border)} cells border it', fontsize=8, pad=3)
    panel(ax, 'A', x=-0.02)
    ax = axs[1]
    # zoom: the wall and its spans drawn along a line, stems as ticks
    nodes, seg, sl, bn = srtree.network(g)
    sp = [s for s, l in enumerate(sl) if l == w]
    ts = sorted([float((nodes[n_] - a) @ u) for s in sp for n_ in seg[s]])
    ts = sorted(set(np.round(ts, 12)))
    for j, (x0, x1) in enumerate(zip(ts[:-1], ts[1:])):
        ax.plot([x0 / L, x1 / L], [0, 0], color=['#222222', '#9a9a96'][j % 2], lw=3.0, solid_capstyle='butt')
        ax.text((x0 + x1) / 2 / L, -0.09, f'{j + 1}', fontsize=6.5, ha='center', va='top', color=MUTED)
    for t in stems:
        e = g['A'][t] if g['hostA'][t] == w else g['B'][t]
        s = (e - a) @ u / L
        o = g['B'][t] if g['hostA'][t] == w else g['A'][t]
        up = 1 if (o - e) @ nrm > 0 else -1
        ax.plot([s, s], [0, 0.32 * up], color=C[1], lw=1.2)
    for end in (0, 1):
        ax.plot([end, end], [-0.25, 0.25], color=INK, lw=1.4)
    ax.text(0.5, 0.68, f'{len(stems)} stems end on it, from both sides', ha='center', fontsize=7.5)
    ax.text(0.5, -0.56, f'{len(ts) - 1} spans $=k-1$;  its two ends rest on 2 hosts', ha='center', fontsize=7.5)
    ax.set_xlim(-0.05, 1.05); ax.set_ylim(-0.7, 0.85); ax.axis('off')
    ax.set_title('the same wall, straightened', fontsize=8, pad=3)
    panel(ax, 'B', x=-0.02)
    save(fig, 'ch09_incidences')
    return dict(wall=int(w + 1), k=int(k[w]), cells=len(border), stems=len(stems), spans=len(ts) - 1)


# ------------------------------------------------------------------ Chapter 10
def _face_schematic(ax, stage):
    """Schematic: a face (cell) of the division as a cycle of the contact network."""
    # cell with five sides; each side lies on a different wall that extends beyond the cell
    P = np.array([[0.0, 0.0], [1.0, 0.0], [1.25, 0.62], [0.55, 1.05], [-0.1, 0.7]])
    walls_ext = [((-0.35, 0.0), (1.45, 0.0)),            # w1 bottom (host of all)
                 ((1.0, 0.0), (1.42, 1.05)),              # w2 right, ends on w1
                 ((1.42 - 0.17 * 0.0, 1.05), (0.1, 1.3)),  # placeholder replaced below
                 ]
    # walls carrying the sides (extended a little past the corners)
    def ext(p, q, a=0.22, b=0.22):
        p, q = np.array(p), np.array(q); d = q - p
        return p - a * d, q + b * d
    sides = [(P[i], P[(i + 1) % 5]) for i in range(5)]
    # T-junction convention: side i+1 ends on side i at corner i+1 (alternate which extends)
    for i, (p, q) in enumerate(sides):
        p2, q2 = ext(p, q, 0.0, 0.25)          # each side's wall runs on past its end corner
        ax.plot([p2[0], q2[0]], [p2[1], q2[1]], color=INK, lw=1.3, solid_capstyle='butt', zorder=2)
    ax.add_patch(Polygon(P, closed=True, fc=C[3], alpha=0.18, ec='none', zorder=0))
    mids = np.array([(p + q) / 2 for p, q in sides])
    # face cycle in the network: consecutive sides meet at a corner, which is a junction = link
    for i in range(5):
        a, b = mids[i], mids[(i + 1) % 5]
        ax.plot([a[0], b[0]], [a[1], b[1]], color=C[0], lw=0.9, ls=(0, (2, 1.5)), zorder=3)
    x = np.array([0.52, 0.42]); th = 0.62
    d = np.array([math.cos(th), math.sin(th)])
    # chord through x: intersect with sides 4 (left, index 4) and 1 (right, index 1)
    def hit(i):
        p, q = sides[i]; M = np.array([d, p - q]).T
        s_, u_ = np.linalg.solve(M, p - x)
        return x + s_ * d, u_
    ends = []
    for i in range(5):
        try:
            e, u_ = hit(i)
            if 0 < u_ < 1:
                ends.append((i, e))
        except np.linalg.LinAlgError:
            pass
    (i1, e1), (i2, e2) = ends[:2]
    if stage >= 1:
        ax.plot([e1[0], e2[0]], [e1[1], e2[1]], color=C[1], lw=1.8, zorder=4)
        ax.scatter(*x, s=14, color=C[1], zorder=6)
        ax.text(x[0] + 0.03, x[1] - 0.1, '$x$', color=C[1], fontsize=8)
    if stage >= 1:
        u = (e1 + e2) / 2
        for i in (i1, i2):
            ax.annotate('', mids[i], u, arrowprops=dict(arrowstyle='-|>', color=C[1], lw=1.0,
                        shrinkA=4, shrinkB=4, mutation_scale=7), zorder=5)
        ax.scatter(*u, s=46, color=C[1], edgecolor='white', linewidth=0.6, zorder=6)
    ax.scatter(mids[:, 0], mids[:, 1], s=46, color=C[0], edgecolor='white', linewidth=0.6, zorder=6)
    for i, m in enumerate(mids):
        ax.text(m[0], m[1], str(i + 1), color='white', fontsize=6.5, fontweight='bold', ha='center',
                va='center', zorder=7)
    if stage == 2:
        # the two daughter faces as cycles: highlight each
        u = (e1 + e2) / 2
        cyc1 = [u] + [mids[j] for j in range(i1, i2 + 1)] + [u]
        cyc2 = [u] + [mids[j % 5] for j in range(i2, i1 + 5 + 1)] + [u]
        for cyc, off, col in ((cyc1, 0.0, C[2]), (cyc2, 0.0, C[4])):
            cyc = np.array(cyc)
            ax.plot(cyc[:, 0], cyc[:, 1], color=col, lw=2.6, alpha=0.35, zorder=1, solid_capstyle='round')
    ax.set_xlim(-0.45, 1.6); ax.set_ylim(-0.25, 1.35); schematic(ax)
    return i1, i2


def ch10_facestep():
    """Schematic of the face-local step in the contact network."""
    fig, axs = figure(1, 3, h=1.75)
    titles = ['a face is a cycle of walls', 'a chord joins two of its sides', 'two faces, $n_1+n_2=n+4$']
    for st, ax in enumerate(axs):
        _face_schematic(ax, st)
        ax.set_title(titles[st], fontsize=8, pad=9)
        panel(ax, 'ABC'[st], x=-0.04, y=1.1)
    save(fig, 'ch10_facestep')


def ch10_kernel():
    k2 = np.load(os.path.join(RES, 'kernel_2D.npz')); k3 = np.load(os.path.join(RES, 'kernel_3D.npz'))
    fig, axs = figure(1, 3, h=1.9)
    ax = axs[0]
    for j, (g, lab) in enumerate(((k2, '2D'), (k3, '3D plates'))):
        kap, H = g['kappa'], g['H']
        kk = np.arange(len(kap)); m = (H >= 30) & (kk >= 2)
        sel = np.unique(np.geomspace(2, kk[m].max(), 24).astype(int)); sel = sel[m[sel]]
        ax.plot(sel, kap[sel] / sel, MARK[j], color=C[j], mfc='none', mew=0.8, label=lab)
        b = float(g['b']); a = float(g['obar']) * (1 - 2 * b)
        xx = np.geomspace(2 if j == 0 else 3, kk[m].max(), 60)
        ax.plot(xx, (a + b * xx) / xx, color=C[j], ls=LS[j], lw=1)
    ax.set_xscale('log'); ax.set_ylim(0, 0.8); ax.set_xlabel('degree $k$'); ax.set_ylabel('$\\kappa(k)/k$')
    ax.text(150, 0.53, '$b=1/2$', color=C[0], fontsize=7, ha='center')
    ax.text(150, 0.71, '$b=2/3$', color=C[1], fontsize=7, ha='center')
    ax.legend(loc='lower right', fontsize=6.5)
    panel(ax, 'A')
    ax = axs[1]
    for j, (g, lab) in enumerate(((k2, '2D'), (k3, '3D'))):
        ax.plot(g['K'], g['Psim'], MARK[j], color=C[j], mfc='none', mew=0.8, label=lab + ' simulation')
        ax.plot(g['K'], g['Pre'], color=C[j], ls=LS[j], lw=1, label=lab + ' rate equation')
    ax.set_xscale('log'); ax.set_yscale('log'); ax.set_xlabel('$k$'); ax.set_ylabel('$\\Pr(k\'\\geq k)$')
    ax.legend(loc='lower left', fontsize=6)
    panel(ax, 'B')
    ax = axs[2]
    K = k2['K'].astype(float); m = K >= 3
    ax.plot(K[m], K[m] ** 2 * k2['Psim'][m], MARK[0], color=C[0], mfc='none', mew=0.8, label='simulation')
    ax.plot(K[m], K[m] ** 2 * k2['Pre'][m], color=C[0], lw=1, label='rate equation')
    ax.axhline(6, color=MUTED, lw=0.8, ls=':')
    ax.text(K[m].max(), 6.15, '6', color=MUTED, fontsize=7, ha='right', va='bottom')
    ax.set_xscale('log'); ax.set_ylim(0, 7.5); ax.set_xlabel('$K$'); ax.set_ylabel('$K^2\\,\\Pr(k\\geq K)$, 2D')
    ax.legend(loc='lower right', fontsize=6.5)
    panel(ax, 'C')
    save(fig, 'ch10_kernel')


def _mu(L, T):
    """Predicted hits of each wall from its birth length and age (P1, lng/exp_review2.py)."""
    i = np.arange(T); cL = L.sum() / np.sqrt(T)
    return 4 * L / cL * (np.sqrt(T) - np.sqrt(i + 1)), i


def ch10_length():
    d = np.load(os.path.join(REPO, 'figs', 'cache_main.npz'))
    T = d['k'].shape[1]
    fig, axs = figure(1, 3, h=1.95)
    ks, mus, iss = [], [], []
    for r in range(d['k'].shape[0]):
        mu_, i_ = _mu(d['L'][r], T)
        ks.append(d['k'][r]); mus.append(mu_); iss.append(i_ + 1)
    k = np.concatenate(ks); mu = np.concatenate(mus); i = np.concatenate(iss)
    interior = (i > 30)
    ax = axs[0]
    y = k[interior] - 2; xm = mu[interior]
    m = (y > 0) & (xm > 0.3)
    ax.hexbin(xm[m], y[m], xscale='log', yscale='log', gridsize=32, bins='log', cmap='Greys', mincnt=1,
              linewidths=0.1)
    xx = np.geomspace(0.3, xm.max(), 20); ax.plot(xx, xx, color=C[1], lw=1.1)
    ax.set_xlabel('predicted hits $\\mu_i$ from length and age'); ax.set_ylabel('received hits $k_i-2$')
    rr = np.corrcoef(xm, y)[0, 1]
    ax.text(0.05, 0.93, f'corr {rr:.2f}', transform=ax.transAxes, fontsize=7)
    panel(ax, 'A')
    ax = axs[1]
    ii = np.arange(1, T + 1)
    edges = np.unique(np.geomspace(1, T, 30).astype(int))
    cx, cy = [], []
    for a, b in zip(edges[:-1], edges[1:]):
        sel = (i >= a) & (i < b)
        if sel.sum() > 20:
            cx.append(T / np.sqrt(a * b)); cy.append(k[sel].mean())
    ax.plot(cx, cy, MARK[0], color=C[0], mfc='none', mew=0.8, label='SR cohorts')
    xx = np.geomspace(1, T, 40); ax.plot(xx, 2 * np.sqrt(xx), color=INK, lw=1, ls='--', label='$2\\sqrt{T/i}$')
    ax.set_xscale('log'); ax.set_yscale('log'); ax.set_xlabel('$T/i$'); ax.set_ylabel('mean degree of cohort $i$')
    ax.legend(loc='upper left', fontsize=6.5)
    panel(ax, 'B')
    ax = axs[2]
    bins = 2.0 ** np.arange(1, 8)
    Ds, ms = [], []
    for a, b in zip(bins[:-1], bins[1:]):
        sel = interior & (mu >= a) & (mu < b)
        if sel.sum() > 50:
            Ds.append(((k[sel] - 2 - mu[sel]) ** 2).mean() / mu[sel].mean()); ms.append(np.sqrt(a * b))
    ax.plot(ms, Ds, MARK[0] + '-', color=C[0], mfc='none', mew=0.8, label='SR walls')
    ax.axhline(1, color=INK, lw=0.9, ls='--'); ax.text(ms[0], 1.12, 'Poisson, $D=1$', fontsize=7, ha='left', va='bottom')
    ax.set_xscale('log'); ax.set_ylim(0, 2.5); ax.set_xlabel('predicted mean $\\mu_i$')
    ax.set_ylabel('dispersion $D$')
    panel(ax, 'C')
    save(fig, 'ch10_length')
    return dict(T=int(T), corr=float(rr), D=[round(v, 2) for v in Ds])


# ------------------------------------------------------------------ Chapter 11
def _cell_net(ax, P, chord, title, extra_walls=(), note=None, ext=None):
    n = len(P)
    sides = [(P[j], P[(j + 1) % n]) for j in range(n)]
    for j, (p, q) in enumerate(sides):
        p, q = np.array(p), np.array(q); dd = q - p
        a_, b_ = ext[j] if ext is not None else (0.0, 0.22)   # pinwheel: run on past the end corner
        ax.plot(*zip(p - a_ * dd, q + b_ * dd), color=INK, lw=1.3, solid_capstyle='butt', zorder=2)
    for (p, q) in extra_walls:
        ax.plot(*zip(p, q), color=INK, lw=1.3, solid_capstyle='butt', zorder=2)
    ax.add_patch(Polygon(P, closed=True, fc=C[3], alpha=0.18, ec='none', zorder=0))
    mids = np.array([(np.array(p) + np.array(q)) / 2 for p, q in sides])
    for j in range(n):
        a, b = mids[j], mids[(j + 1) % n]
        ax.plot(*zip(a, b), color=C[0], lw=0.9, ls=(0, (2, 1.5)), zorder=3)
    (e1, j1), (e2, j2) = chord
    ax.plot(*zip(e1, e2), color=C[1], lw=1.8, zorder=4)
    u = (np.array(e1) + np.array(e2)) / 2
    for j in (j1, j2):
        ax.plot(*zip(u, mids[j]), color=C[1], lw=1.1, zorder=4)
    ax.scatter(mids[:, 0], mids[:, 1], s=40, color=C[0], edgecolor='white', linewidth=0.6, zorder=6)
    ax.scatter(*u, s=40, color=C[1], edgecolor='white', linewidth=0.6, zorder=6)
    if note:
        ax.text(*note[0], note[1], fontsize=7, ha='center', va='center', color=INK)
    ax.set_title(title, fontsize=8, pad=9)
    schematic(ax)


def ch11_closures():
    """Schematic: corner cut (triangle), cut across (square), closure through a link off the face."""
    fig, axs = figure(1, 3, h=1.85)
    Q = [(0, 0), (1, 0), (1, 1), (0, 1)]
    _cell_net(axs[0], Q, (((0.0, 0.62), 3), ((0.4, 1.0), 2)), 'corner cut: triangle')
    _cell_net(axs[1], Q, (((0.0, 0.30), 3), ((1.0, 0.72), 1)), 'cut across: square')
    # cell whose left and right walls meet above the cell (outside it)
    P = [(0, 0), (1.2, 0), (0.45, 1.0), (0, 1.0)]
    cx = lambda y: 1.2 * (1 - y / 1.6)
    ext = [((0.0, 1.0), (0.0, 1.6)), ((cx(1.0), 1.0), (0.0, 1.6))]
    _cell_net(axs[2], P, (((0.0, 0.45), 3), ((cx(0.45), 0.45), 1)), 'link off the face', extra_walls=ext,
              ext=[(0.2, 0.15), (0.0, 0.0), (0.0, 0.0), (0.0, 0.2)])
    axs[2].scatter(0, 1.6, s=12, color=INK, zorder=7)
    axs[2].annotate('walls meet here', (0.0, 1.6), xytext=(0.75, 1.55), fontsize=6.5, va='center',
                    arrowprops=dict(arrowstyle='-', lw=0.5, color=INK))
    for ax, s in zip(axs, 'ABC'):
        ax.set_xlim(-0.3, 1.45); ax.set_ylim(-0.3, 1.75)
        panel(ax, s, x=-0.04, y=1.1)
    save(fig, 'ch11_closures')


def ch11_ck():
    hdr = open(os.path.join(RES, 'ck_T100000.txt')).readline()
    p0 = float(hdr.split('p0(birth triangle)=')[1].split()[0]); p = float(hdr.split('(through p0)=')[1].split()[0])
    d = np.load(os.path.join(REPO, 'figs', 'cache_main.npz'))
    k = d['k'].ravel(); kn = d['knn'].ravel(); T = d['k'].shape[1]
    Cn = d['C'].ravel()
    edges = np.unique(np.geomspace(2, k.max() + 1, 16).astype(int))
    bk, bC, bkC = [], [], []
    for a, b in zip(edges[:-1], edges[1:]):
        sel = (k >= a) & (k < b)
        if sel.sum() >= 5:
            bk.append(k[sel].mean()); bC.append(Cn[sel].mean()); bkC.append((k[sel] * Cn[sel]).mean())
    bk, bC, bkC = map(np.array, (bk, bC, bkC))
    fig, axs = figure(1, 3, h=1.9)
    ax = axs[0]
    ax.plot(bk, bC, MARK[0], color=C[0], mfc='none', mew=0.8, label='SR, $T=10^5$')
    kk = np.arange(2, 500)
    ax.plot(kk, 2 * (p0 + p * (kk - 2)) / (kk * (kk - 1.0)), color=INK, lw=1, label='Eq. (11.1)')
    ax.plot(kk, 2 * p / kk, color=MUTED, lw=0.8, ls=':', label='$2p/k$')
    ax.set_xscale('log'); ax.set_yscale('log'); ax.set_xlabel('$k$'); ax.set_ylabel('$C(k)$')
    ax.legend(loc='lower left', fontsize=6.5)
    panel(ax, 'A')
    ax = axs[1]
    ax.plot(bk, bkC, MARK[0] + '-', color=C[0], mfc='none', mew=0.8, lw=0.8)
    ax.axhline(2 * p, color=INK, lw=0.9, ls='--'); ax.text(2.2, 2 * p + 0.05, f'$2p={2 * p:.2f}$', fontsize=7)
    ax.set_xscale('log'); ax.set_ylim(0, 1.6); ax.set_xlabel('$k$'); ax.set_ylabel('$k\\,C(k)$')
    panel(ax, 'B')
    ax = axs[2]
    kb = np.unique(np.geomspace(2, k.max(), 18).astype(int))
    nb = [(np.sqrt(kb[j] * kb[j + 1]), kn[(k >= kb[j]) & (k < kb[j + 1])].mean())
          for j in range(len(kb) - 1) if ((k >= kb[j]) & (k < kb[j + 1])).sum() > 5]
    nb = np.array(nb)
    ax.plot(nb[:, 0], nb[:, 1], MARK[0] + '-', color=C[0], mfc='none', mew=0.8, lw=0.8)
    ax.axhline(np.log(T), color=INK, lw=0.9, ls='--'); ax.text(2.2, np.log(T) - 1.2, '$\\ln T$', fontsize=7)
    ax.set_xscale('log'); ax.set_ylim(0, 22); ax.set_xlabel('$k$'); ax.set_ylabel('$k_{nn}(k)$')
    panel(ax, 'C')
    save(fig, 'ch11_ck')
    return dict(p0=p0, p=p)


def _netasym():
    A = json.load(open(os.path.join(BRES, 'net_asym_T20000.json')))
    out = {}
    for a in A:
        out.setdefault(a['rule'], []).append(a)
    return out


def ch11_rulespace():
    N = _netasym()
    fig, axs = figure(1, 3, h=2.0)
    ax = axs[0]
    for j, r in enumerate(RULES6):
        col, mk = RULE[r]
        v = np.array([a['Cmean'] for a in N[r]])
        ax.scatter(v.mean(), 5 - j, s=26, color=col, marker=mk, zorder=3)
        ax.text(v.mean() + 0.025, 5 - j, f'{v.mean():.2f}', fontsize=6.5, va='center')
    ax.set_yticks(range(6)); ax.set_yticklabels(RULES6[::-1]); ax.set_xlim(-0.02, 0.6)
    ax.set_xlabel('mean clustering $\\langle C\\rangle$')
    panel(ax, 'A', x=-0.42)
    ax = axs[1]
    ks = [0, 0.2, 0.4, 0.6, 0.8, 1.0]
    names = ['kappa0', 'kappa0.2', 'kappa0.4', 'kappa0.6', 'kappa0.8', 'kappa1']
    cm = [np.mean([a['Cmean'] for a in N[n]]) for n in names]
    ce = [np.std([a['Cmean'] for a in N[n]]) for n in names]
    ax.errorbar(ks, cm, yerr=ce, fmt='o-', color=C[0], mfc='none', mew=0.8, capsize=1.5, lw=0.9)
    ax.text(0.0, cm[0] + 0.03, 'balanced', fontsize=6.5, ha='left')
    ax.text(1.0, cm[-1] + 0.03, 'centroid', fontsize=6.5, ha='right')
    ax.set_xlabel('cut-angle spread $\\kappa$'); ax.set_ylabel('$\\langle C\\rangle$'); ax.set_ylim(0, 0.36)
    panel(ax, 'B')
    ax = axs[2]
    for j, r in enumerate(RULES6):
        col, mk = RULE[r]
        if r == 'rect':
            continue
        acc = {}
        for a in N[r]:
            for b in a['Ck']:
                acc.setdefault((b[0], b[1]), []).append((b[2], b[3]))
        rows = sorted((math.sqrt(lo * min(hi, 256)), sum(n * c for n, c in v) / sum(n for n, c in v),
                       sum(n for n, c in v)) for (lo, hi), v in acc.items())
        rows = np.array([q for q in rows if q[2] >= 40])
        ax.plot(rows[:, 0], rows[:, 1], marker=mk, color=col, mfc='none', mew=0.8, lw=0.7, ms=3, label=r)
    ax.set_xscale('log'); ax.set_yscale('log'); ax.set_xlabel('$k$'); ax.set_ylabel('$C(k)$')
    ax.set_ylim(4e-4, 1.2); ax.legend(fontsize=6, loc='lower left', ncol=1, handlelength=1.5)
    panel(ax, 'C')
    save(fig, 'ch11_rulespace')
    return {r: round(float(np.mean([a['Cmean'] for a in N[r]])), 3) for r in RULES6 + names}


# ------------------------------------------------------------------ Chapter 12
def _adj(g):
    T = g['T']; nb = [[] for _ in range(T)]
    for a, b in contact_edges(g):
        nb[a].append(b); nb[b].append(a)
    return nb


def _paths(nb, s, t):
    """distance, number of shortest paths, and the set of nodes on some shortest s-t path"""
    from collections import deque
    def bfs(src):
        d = {src: 0}; n = {src: 1}; q = deque([src])
        while q:
            u = q.popleft()
            for v in nb[u]:
                if v not in d:
                    d[v] = d[u] + 1; n[v] = n[u]; q.append(v)
                elif d[v] == d[u] + 1:
                    n[v] += n[u]
        return d, n
    ds, ns = bfs(s); dt, nt = bfs(t)
    D = ds[t]
    on = [u for u in ds if u in dt and ds[u] + dt[u] == D]
    return D, ns[t], on


def ch12_pathdraw():
    """All fewest-turn paths between two walls, in an SR and a rect division."""
    fig, axs = figure(1, 3, h=1.85)
    out = {}
    for ax, rule, seed, lab in ((axs[0], 'SR', 5, 'A'), (axs[1], 'rect', 5, 'B')):
        T = 160
        g = division(T, seed, rule)
        nb = _adj(g)
        mid = 0.5 * (g['A'] + g['B'])
        # a typical pair: sample pairs of late interior walls in one component; take the median
        # distance d0, and among pairs at d0 the pair with the median multiplicity
        rng = np.random.default_rng(1)
        ok = [t for t in range(T // 2, T) if g['hostA'][t] >= 0 and g['hostB'][t] >= 0]
        samp = []
        for _ in range(400):
            a, b = rng.choice(ok, 2, replace=False)
            try:
                D_, mu_, _ = _paths(nb, int(a), int(b))
            except KeyError:
                continue
            samp.append((D_, mu_, int(a), int(b)))
        dd = np.array([q[0] for q in samp]); d0 = int(np.median(dd))
        at = sorted([q for q in samp if q[0] == d0], key=lambda q: q[1])
        _, _, a, b = at[len(at) // 2]
        D, mu, on = _paths(nb, a, b)
        out[rule + '_sample'] = dict(median_d=d0, median_mu_all=float(np.median([q[1] for q in samp])),
                                     n=len(samp))
        segs = [[tuple(g['A'][t]), tuple(g['B'][t])] for t in range(T)]
        ax.add_collection(LineCollection(segs, linewidths=0.5, colors=LIGHT, zorder=1))
        ax.add_collection(LineCollection([segs[t] for t in on], linewidths=1.8, colors=C[0], zorder=2))
        ax.add_collection(LineCollection([segs[a], segs[b]], linewidths=3.0, colors=C[1], zorder=3))
        for t in (a, b):
            ax.scatter(*mid[t], s=22, color=C[1], edgecolor='white', linewidth=0.6, zorder=4)
        frame(ax, lw=0.9, color=MUTED); schematic(ax); ax.set_xlim(-0.02, 1.02); ax.set_ylim(-0.02, 1.02)
        ax.set_title(f'{rule}: $d={D}$, $\\mu={mu}$', fontsize=8, pad=9)
        panel(ax, lab, x=-0.02, y=1.1)
        out[rule] = dict(d=int(D), mu=int(mu), walls_on_paths=len(on))
    ax = axs[2]
    rng = np.random.default_rng(2)
    for j, rule in enumerate(('SR', 'balanced', 'rect')):
        col, mk = RULE[rule]
        g = division(2000, 1, rule); nb = _adj(g); T = g['T']
        ok = [t for t in range(T // 2, T) if g['hostA'][t] >= 0 and g['hostB'][t] >= 0]
        mus = []
        while len(mus) < 300:
            a, b = rng.choice(ok, 2, replace=False)
            try:
                mus.append(_paths(nb, int(a), int(b))[1])
            except KeyError:
                pass
        mus = np.sort(mus); cc = 1 - np.arange(len(mus)) / len(mus)
        ax.step(mus, cc, where='post', color=col, ls=LS[j], lw=1.0, label=rule)
        out[rule + '_T2000_median_mu'] = float(np.median(mus))
    ax.set_xscale('log'); ax.set_yscale('log'); ax.set_ylim(3e-3, 1.2)
    ax.set_xlabel('multiplicity $\\mu$'); ax.set_ylabel('$\\Pr(\\mu\'\\geq\\mu)$')
    ax.legend(fontsize=6.5, loc='lower left'); ax.set_title('300 pairs, $T=2000$', fontsize=8, pad=9)
    panel(ax, 'C', y=1.1)
    save(fig, 'ch12_pathdraw')
    return out


def ch12_paths():
    rows = list(csv.DictReader(open(os.path.join(RES, 'paths2_scaling.csv'))))
    old = list(csv.DictReader(open(os.path.join(RES, 'paths_scaling.csv'))))
    ctl = list(csv.DictReader(open(os.path.join(RES, 'paths2_control.csv'))))
    fig, axs = figure(1, 3, h=1.95)
    models = (('SR', 'SR', rows), ('SR*', 'SR$^*$ (randomized)', rows), ('DM', 'edge attachment', rows),
              ('U-padj', 'surrogate', old))
    ax = axs[0]
    for j, (m, lbl, src) in enumerate(models):
        Ts = sorted({int(r['T']) for r in src if r['model'] == m and int(r['T']) <= 100000})
        v = [np.array([float(r['meand']) for r in src if r['model'] == m and int(r['T']) == t]) for t in Ts]
        ax.errorbar(Ts, [x.mean() for x in v], yerr=[x.std(ddof=1) / np.sqrt(len(x)) for x in v],
                    fmt=MARK[j], ls=LS[j], color=C[j], mfc='none', mew=0.8, ms=3.5, label=lbl,
                    capsize=1.2, lw=0.9)
    ax.set_xscale('log'); ax.set_xlabel('$T$'); ax.set_ylabel('mean distance $\\langle d\\rangle$')
    ax.legend(fontsize=6, loc='upper left')
    panel(ax, 'A')
    ax = axs[1]
    for j, (m, lbl, src) in enumerate(models[:3]):
        Ts = sorted({int(r['T']) for r in rows if r['model'] == m and int(r['T']) <= 100000})
        v = [np.array([float(r['mu']) / (float(r['c2']) / math.e) for r in rows
                       if r['model'] == m and int(r['T']) == t]) for t in Ts]
        ax.errorbar(Ts, [x.mean() for x in v], yerr=[x.std(ddof=1) / np.sqrt(len(x)) for x in v],
                    fmt=MARK[j], ls=LS[j], color=C[j], mfc='none', mew=0.8, ms=3.5, label=lbl,
                    capsize=1.2, lw=0.9)
    ax.axhline(1, color=MUTED, lw=0.8, ls=':')
    ax.set_xscale('log'); ax.set_xlabel('$T$'); ax.set_ylabel('$\\langle\\mu\\rangle/(c_2/e)$')
    panel(ax, 'B')
    ax = axs[2]
    for j, (fam, lbl) in enumerate((('SR', 'SR variants'), ('surr', 'surrogate, $p_4$ varied'))):
        names = [n for n in dict.fromkeys(r['variant'] for r in ctl) if n.startswith(fam)]
        for q, n in enumerate(names):
            v = [r for r in ctl if r['variant'] == n]
            tri = np.mean([float(r['tri']) for r in v]); dlt = np.array([float(r['delta']) for r in v])
            ax.errorbar(tri, dlt.mean(), yerr=dlt.std(ddof=1) / np.sqrt(len(dlt)), fmt=MARK[j], color=C[j],
                        mfc='none', mew=0.8, capsize=1.2, label=lbl if q == 0 else None)
    ax.set_xlabel('fraction closing a triangle'); ax.set_ylabel('$\\Delta\\langle\\ln\\mu\\rangle$')
    ax.set_ylim(0, 3.3); ax.legend(fontsize=6, loc='upper right')
    panel(ax, 'C')
    save(fig, 'ch12_paths')


def ch12_gamma():
    g = list(csv.DictReader(open(os.path.join(RES, 'geometry.csv'))))
    pol = list(csv.DictReader(open(os.path.join(RES, 'polar.csv'))))
    names = {'SR0': 'SR, zero thickness', 'a1.0_l0.1': 'thickness $\\alpha=1$, $\\lambda_0=0.1$',
             'a0.5_l0.03': 'thickness $\\alpha=0.5$, $\\lambda_0=0.03$', 'a0.25_l0.01': 'jammed, $\\alpha=0.25$',
             'a0_l0.02': 'jammed, $\\alpha=0$', 'set_0_90': 'angles $\\{0,\\pi/2\\}$',
             'set_0_60_120': 'angles $\\{0,\\pi/3,2\\pi/3\\}$', 'vm_k16': 'global alignment, $\\kappa=16$',
             'q0': 'selection $\\propto A^0$', 'q2': 'selection $\\propto A^2$',
             'grad_x': 'density gradient', 'field_circ': 'polarized (circular field)'}
    rows = []
    for key, lbl in names.items():
        v = [float(r['gmle10']) for r in g if r['name'] == key]
        c = [float(r['Cmean']) for r in g if r['name'] == key]
        if v:
            rows.append((lbl, np.mean(v), np.std(v), np.mean(c)))
    fig, axs = figure(1, 2, h=2.45, gridspec_kw=dict(width_ratios=[1.45, 1]))
    ax = axs[0]
    y = np.arange(len(rows))[::-1]
    for yy, r in zip(y, rows):
        pol_ = 'polar' in r[0]
        ax.errorbar(r[1], yy, xerr=r[2], fmt='D' if pol_ else 'o', color=C[1] if pol_ else C[0], ms=3.5,
                    capsize=1.2, lw=0.8)
        ax.text(3.17, yy, f'{r[3]:.2f}', va='center', fontsize=6.5)
    ax.text(3.17, len(rows) - 0.3, '$\\langle C\\rangle$', fontsize=7)
    ax.set_yticks(y); ax.set_yticklabels([r[0] for r in rows], fontsize=6.5)
    ax.axvline(3, color=INK, lw=0.7, ls='--'); ax.axvline(2.5, color=MUTED, lw=0.7, ls=':')
    ax.set_xlim(2.3, 3.3); ax.set_xlabel('$\\hat\\gamma$ ($k\\geq10$)')
    panel(ax, 'A', x=-0.62)
    ax = axs[1]
    for j, (field, lbl) in enumerate((('circ', 'circular field'), ('wave', 'wave field'))):
        pf = sorted({float(r['pfield']) for r in pol if r['field'] == field and r['T'] == '30000'})
        vals = [np.array([float(r['gmle10']) for r in pol if r['field'] == field and r['T'] == '30000'
                          and float(r['pfield']) == q]) for q in pf]
        sr = [float(r['gmle10']) for r in g if r['name'] == 'SR0']
        gv = [np.mean(sr)] + [v.mean() for v in vals]; ge = [np.std(sr)] + [(v.max() - v.min()) / 2 for v in vals]
        ax.errorbar([0.0] + pf, gv, yerr=ge, fmt=MARK[j + 1], ls=LS[j], color=C[j + 1], mfc='none',
                    mew=0.8, capsize=1.2, lw=0.9, label=lbl)
    ax.axhline(3, color=INK, lw=0.7, ls='--')
    ax.set_xlabel('fraction following the field'); ax.set_ylabel('$\\hat\\gamma$ ($k\\geq10$)')
    ax.set_ylim(2.3, 3.1); ax.legend(fontsize=6.5, loc='lower left')
    panel(ax, 'B')
    save(fig, 'ch12_gamma')


def ch12_fields():
    """Divisions under uniform angles and under orientation fields, and their degree laws."""
    import srcells
    circ = lambda x, y: math.atan2(y - 0.5, x - 0.5) + math.pi / 2
    wave = lambda x, y: math.pi * (x + y)
    cases = (('uniform angles', dict()), ('circular field', dict(angle='field', field=circ)),
             ('wave field', dict(angle='field', field=wave)))
    fig = plt.figure(figsize=(W, 3.75), layout='constrained')
    gs = fig.add_gridspec(2, 3, height_ratios=[1, 0.78])
    out = {}
    for j, (lbl, kw) in enumerate(cases):
        ax = fig.add_subplot(gs[0, j])
        o = srcells.run(500, seed=2, **kw)
        segs = [[(e[0], e[1]), (e[2], e[3])] for e in o['ends']]
        ax.add_collection(LineCollection(segs, linewidths=thick(len(segs), 1.4, 0.3), colors=INK))
        frame(ax, lw=1.2); schematic(ax); ax.set_xlim(-0.02, 1.02); ax.set_ylim(-0.02, 1.02)
        ax.set_title(lbl, fontsize=8, pad=3)
        panel(ax, 'ABC'[j], x=-0.02)
    ax = fig.add_subplot(gs[1, :])
    for j, (lbl, kw) in enumerate(cases):
        ks = []
        for sd in (1, 2):
            o = srcells.run(20000, seed=sd, **kw)
            h = o['hit']; T = o['T']
            k = np.bincount(h[h >= 0], minlength=T) + 2
            ks.append(k)
        k = np.concatenate(ks)
        K = np.unique(np.geomspace(3, k.max(), 30).astype(int))
        cc = np.array([(k >= q).mean() for q in K])
        m = cc * len(k) >= 10
        ax.plot(K[m], cc[m], MARK[j], color=C[j], mfc='none', mew=0.8, ms=3, label=lbl)
        out[lbl] = int(k.max())
    KK = np.geomspace(3, 400, 40)
    ax.plot(KK, 6 / (KK * (KK + 1)), color=INK, lw=0.9, ls='--', label='$6/[k(k+1)]$, $\\gamma=3$')
    ax.plot(KK, 1.6 * KK ** -1.45, color=MUTED, lw=0.9, ls=':', label='guide, slope $-1.45$ ($\\gamma\\simeq2.45$)')
    ax.set_xscale('log'); ax.set_yscale('log'); ax.set_xlabel('$k$'); ax.set_ylabel('$\\Pr(k\'\\geq k)$')
    ax.legend(fontsize=6.5, loc='lower left', ncol=2)
    panel(ax, 'D', x=-0.07)
    save(fig, 'ch12_fields')
    return out


# ------------------------------------------------------------------ Chapter 13
def ch13_networks():
    """Contact networks of the six rules look alike; their clustering does not."""
    N = _netasym()
    fig, axs = figure(2, 3, h=3.45)
    for j, r in enumerate(RULES6):
        ax = axs.ravel()[j]
        T = 250
        g = division(T, 4, r)
        k = degrees(g); mid = 0.5 * (g['A'] + g['B'])
        segs = [[tuple(g['A'][t]), tuple(g['B'][t])] for t in range(T)]
        ax.add_collection(LineCollection(segs, linewidths=0.35, colors=LIGHT, zorder=1))
        E = contact_edges(g)
        col, mk = RULE[r]
        ax.add_collection(LineCollection([[mid[a], mid[b]] for a, b in E], linewidths=0.4, colors=col,
                                         alpha=0.85, zorder=2))
        ax.scatter(mid[:, 0], mid[:, 1], s=1 + 1.4 * k, color=col, marker='o', edgecolor='white',
                   linewidth=0.2, zorder=3)
        frame(ax, lw=0.7, color=MUTED); schematic(ax); ax.set_xlim(-0.02, 1.02); ax.set_ylim(-0.02, 1.02)
        cm = np.mean([a['Cmean'] for a in N[r]])
        ax.set_title(f'{r}:  $\\langle C\\rangle={cm:.2f}$', fontsize=8, pad=2)
    save(fig, 'ch13_networks')


def ch13_shared():
    N = _netasym()
    fig, axs = figure(1, 3, h=1.95)
    Ks = np.array([3, 4, 6, 8, 12, 16, 24, 32, 48, 64, 96, 128])
    ax = axs[0]
    for r in RULES6:
        col, mk = RULE[r]
        cc = np.mean([[a['ccdf'][str(K)] for K in Ks] for a in N[r]], axis=0)
        m = cc * 4 * 20000 >= 20
        ax.plot(Ks[m], (Ks ** 2 * cc)[m], marker=mk, color=col, mfc='none', mew=0.8, ms=3, lw=0.7, label=r)
    ax.axhline(6, color=MUTED, lw=0.8, ls=':')
    ax.set_xscale('log'); ax.set_ylim(0, 8); ax.set_xlabel('$K$'); ax.set_ylabel('$K^2\\,\\Pr(k\\geq K)$')
    ax.legend(fontsize=5.5, loc='lower right', ncol=2, handlelength=1.2, columnspacing=0.6)
    panel(ax, 'A')
    ax = axs[1]
    aa = np.array([0.25, 0.5, 1.0])
    for j, r in enumerate(RULES6):
        col, mk = RULE[r]
        v = np.mean([a['ht_moments'] for a in N[r]], axis=0)
        ax.plot(aa * (1 + 0.025 * (j - 2.5)), v, marker=mk, ls='none', color=col, mfc='none', mew=0.8, ms=3.5)
    xx = np.linspace(0.2, 1.05, 50); ax.plot(xx, 1 / (1 + 2 * xx), color=INK, lw=0.9, label='$1/(1+2a)$')
    ax.set_xlabel('moment order $a$'); ax.set_ylabel('$\\langle(h/t)^a\\rangle$'); ax.legend(fontsize=6.5)
    panel(ax, 'B')
    ax = axs[2]
    for j, r in enumerate(RULES6):
        col, mk = RULE[r]
        v = np.array([a['meand'] for a in N[r]])
        ax.scatter(v.mean(), 5 - j, color=col, marker=mk, s=24)
    ax.set_yticks(range(6)); ax.set_yticklabels(RULES6[::-1], fontsize=6.5)
    ax.set_xlim(5, 10); ax.set_xlabel('mean distance $\\langle d\\rangle$')
    panel(ax, 'C', x=-0.42)
    save(fig, 'ch13_shared')


def ch13_notseen():
    A = _netasym()
    F = json.load(open(os.path.join(BRES, 'net_fig.json')))['dist']
    fig, axs = figure(1, 3, h=1.95)
    edges = np.linspace(0, 0.5, 21); midf = 0.5 * (edges[1:] + edges[:-1])
    ax = axs[0]
    for r in ('SR', 'uniform', 'rect', 'centroid', 'balanced', 'regular'):
        col, mk = RULE[r]
        v = [a['frac_hist'] for a in A[r] if 'frac_hist' in a and np.sum(a['frac_hist']) > 0]
        if not v:
            continue
        h = np.sum(v, axis=0).astype(float); h /= h.sum() * (edges[1] - edges[0])
        ax.plot(midf, np.where(h > 0, h, np.nan), marker=mk, color=col, mfc='none', mew=0.7, ms=2.6, lw=0.7, label=r)
    ax.axvline(4 / 9, color=MUTED, lw=0.6, ls=':')
    ax.set_yscale('log'); ax.set_xlim(0, 0.5); ax.set_ylim(0.3, 300)
    ax.set_xlabel('smaller-daughter fraction $f$'); ax.set_ylabel('density $p(f)$')
    fig.legend(*ax.get_legend_handles_labels(), loc='outside upper center', ncol=6, fontsize=6.5,
               handlelength=1.6, columnspacing=1.0, frameon=False)
    panel(ax, 'A')
    ax = axs[1]
    for r in RULES6:
        col, mk = RULE[r]
        d = F[r]; gg = np.array(d['elong_grid']); y = np.array(d['elong_ccdf']); m = y > 0
        ax.plot(gg[m], y[m], marker=mk, markevery=8, color=col, mfc='none', mew=0.7, ms=2.8, lw=0.8)
    ax.set_xscale('log'); ax.set_yscale('log'); ax.set_xlim(1, 1e4); ax.set_ylim(1e-5, 1.5)
    ax.set_xlabel('cell elongation $e$'); ax.set_ylabel('$\\Pr(e\'\\geq e)$')
    panel(ax, 'B')
    ax = axs[2]
    for r in RULES6:
        col, mk = RULE[r]
        d = F[r]; gg = np.array(d['span_grid']); y = np.array(d['span_ccdf']); m = (y > 0) & (gg >= 0.3)
        ax.plot(gg[m], y[m], marker=mk, markevery=10, color=col, mfc='none', mew=0.7, ms=2.8, lw=0.8)
    ax.set_xscale('log'); ax.set_yscale('log'); ax.set_ylim(1e-6, 1.5)
    ax.set_xlabel('span length $\\ell_s\\sqrt{T}$'); ax.set_ylabel('$\\Pr(\\ell\'\\geq\\ell_s)$')
    panel(ax, 'C')
    save(fig, 'ch13_notseen')


def ch13_golden():
    """Aligned and anti-aligned golden divisions: same network statistics, different straight lines."""
    import qdiv
    r0 = 1 / qdiv.TAU ** 2
    rules = (('aligned', ('largest', r0, 'perp')), ('anti-aligned', ('largest', ('avoid', r0, 'low'), 'perp')))
    fig = plt.figure(figsize=(W, 2.15), layout='constrained')
    gsp = fig.add_gridspec(1, 3, width_ratios=[1, 1, 1.15])
    out = {}
    for j, (lbl, rule) in enumerate(rules):
        ax = fig.add_subplot(gsp[0, j])
        g = qdiv.run(89, rule, seed=0)
        segs = [[tuple(g['A'][t]), tuple(g['B'][t])] for t in range(g['T'])]
        ax.add_collection(LineCollection(segs, linewidths=0.7, colors=INK))
        # spanning lines: maximal straight unions of collinear walls touching both opposite sides
        lines = {}
        for t in range(g['T']):
            a, b = g['A'][t], g['B'][t]
            if abs(a[0] - b[0]) < 1e-12:
                lines.setdefault(('v', round(a[0], 10)), []).append((min(a[1], b[1]), max(a[1], b[1])))
            else:
                lines.setdefault(('h', round(a[1], 10)), []).append((min(a[0], b[0]), max(a[0], b[0])))
        nspan = 0
        for (o, c), iv in lines.items():
            iv.sort(); cov = 0.0; ok = abs(iv[0][0]) < 1e-9
            for lo, hi in iv:
                if lo > cov + 1e-9:
                    ok = False; break
                cov = max(cov, hi)
            if ok and cov > 1 - 1e-9:
                nspan += 1
                if o == 'v':
                    ax.plot([c, c], [0, 1], color=C[1], lw=1.8, zorder=3)
                else:
                    ax.plot([0, 1], [c, c], color=C[1], lw=1.8, zorder=3)
        frame(ax, lw=1.0); schematic(ax); ax.set_xlim(-0.02, 1.02); ax.set_ylim(-0.02, 1.02)
        ax.set_title(f'{lbl}: $m={nspan}$', fontsize=8, pad=9)
        panel(ax, 'AB'[j], x=-0.02, y=1.1)
        out[lbl] = nspan
    ax = fig.add_subplot(gsp[0, 2])
    for j, (lbl, rule) in enumerate(rules):
        g = qdiv.run(20000, rule, seed=0)
        h = np.concatenate([g['hostA'], g['hostB']]); h = h[h >= 0]
        k = np.bincount(h, minlength=g['T']) + 2
        K = np.unique(np.geomspace(3, k.max(), 22).astype(int))
        cc = np.array([(k >= q).mean() for q in K]); m = cc * len(k) >= 10
        ax.plot(K[m], K[m] ** 2 * cc[m], marker=MARK[j], ls=LS[j], color=C[j], mfc='none', mew=0.8, ms=3,
                lw=0.8, label=lbl)
        out[lbl + '_kmax'] = int(k.max())
    ax.set_xscale('log'); ax.set_ylim(0, 10); ax.set_xlabel('$K$'); ax.set_ylabel('$K^2\\,\\Pr(k\\geq K)$')
    ax.legend(fontsize=6.5, loc='upper left'); ax.set_title('degree law, $T=2\\times10^4$', fontsize=8, pad=9)
    panel(ax, 'C')
    save(fig, 'ch13_golden')
    return out


FIGS_ALL = ['ch09_three_graphs', 'ch09_large', 'ch09_incidences', 'ch10_facestep', 'ch10_kernel',
            'ch10_length', 'ch11_closures', 'ch11_ck', 'ch11_rulespace', 'ch12_pathdraw', 'ch12_paths',
            'ch12_gamma', 'ch12_fields', 'ch13_networks', 'ch13_shared', 'ch13_notseen', 'ch13_golden']

if __name__ == '__main__':
    names = sys.argv[1:] or FIGS_ALL
    for n in names:
        print(n, globals()[n](), flush=True)
