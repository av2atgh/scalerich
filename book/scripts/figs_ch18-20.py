"""Book figures for Chapters 18-20 (plant walls; veins and the cytoskeleton; a recipe for design).

Run from anywhere:  ~/av2atg/scalerich/bio/.venv/bin/python figs_ch18-20.py [name ...]
With no argument every figure is drawn. Each function writes book/figs/<name>.pdf.
Data: bio/results/*, bio/data/venation/*.npz, bio/data/raw/plant_willis2016 (label images),
bio/figs/cache_hld_null.npz; fresh small runs of beyond/divisions.py, classes/qdiv.py and
bio/model/plantdiv.py. Schematic panels are idealized drawings and are labelled as such.
"""
import os, sys, json, glob, math
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from bookstyle import *                     # noqa: F401,F403
import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection, PolyCollection
from matplotlib.colors import LinearSegmentedColormap

BIO = os.path.join(REPO, 'bio')
RES = os.path.join(BIO, 'results')
for p in (os.path.join(BIO, 'images'), os.path.join(BIO, 'model'),
          os.path.join(REPO, 'beyond'), os.path.join(REPO, 'classes')):
    sys.path.insert(0, p)

# one-hue sequential ramp (blue 250 -> 700 of the reference palette) for birth times
BLUES = LinearSegmentedColormap.from_list('bk_blues', ['#86b6ef', '#2a78d6', '#1c5cab', '#0d366b'])
RED = C[1]          # highlight (orange slot) for "the newest wall"


def jl(name):
    return json.load(open(os.path.join(RES, name)))


# ============================================================ helpers: divisions
def div_segments(rule, T, seed):
    import divisions
    r = divisions.run(T, seed=seed, rule=rule)
    return [(a[0], a[1], b[0], b[1]) for a, b in zip(r['A'], r['B'])], r


def draw_square(ax, lw=1.6):
    ax.plot([0, 1, 1, 0, 0], [0, 0, 1, 1, 0], color=INK, lw=lw, solid_capstyle='round', zorder=3)


def width_by_birth(n, w0=1.5, w1=0.3, alpha=0.5):
    t = np.arange(1, n + 1)
    return w1 + (w0 - w1) * t ** (-alpha)


# ============================================================ meristem lineage
def lineage(plant='plant1'):
    """Label images and wall-line identities for every time point (logic of images/meristem.run)."""
    import meristem
    import re, ast
    ROOT = meristem.ROOT
    files = glob.glob(f'{ROOT}/{plant}/segmentation_tiffs/*hrs_*.tif.gz')
    times = sorted({int(re.match(r'(\d+)hrs', f.split('/')[-1]).group(1)) for f in files})
    frames = {}
    for t in times:
        f = [x for x in files if x.split('/')[-1].startswith(f'{t}hrs_')][0]
        lab, h = meristem.load_proj(f)
        V, E, vl, walls = meristem.frame(lab)
        frames[t] = dict(lab=lab, E=E, walls=walls)
    nid = [0]; line = {}; birth = {}
    t0 = times[0]
    for ab in frames[t0]['walls']:
        if ab[0] == 0:
            continue
        line[(t0, ab)] = nid[0]; birth[nid[0]] = None; nid[0] += 1
    for ta, tb in zip(times[:-1], times[1:]):
        mom = {}
        if tb - ta == 4:
            try:
                mom, _ = meristem.tracking(plant, ta, tb)
            except FileNotFoundError:
                mom = {}
        for ab in frames[tb]['walls']:
            if ab[0] == 0:
                continue
            a, b = ab; ma, mb = mom.get(a), mom.get(b)
            if ma is None or mb is None:
                lid = None
            elif ma == mb:
                lid = nid[0]; birth[lid] = tb; nid[0] += 1
            else:
                lid = line.get((ta, (min(ma, mb), max(ma, mb))))
            if lid is None:
                lid = nid[0]; birth[lid] = 'unknown'; nid[0] += 1
            line[(tb, ab)] = lid
    return times, frames, line, birth


def _wall_segments(E, keep=None):
    out = []
    for u, v, pts, ab in E:
        if ab[0] == 0:
            continue
        if keep is not None and not keep(ab):
            continue
        out.append((ab, np.asarray(pts, float)[:, ::-1]))
    return out


# ============================================================ Ch. 18
def ch18_twosenses():
    """A: Cowan division (SR, 40 cuts), newest cut highlighted. B: meristem L1 patch, walls born in
    the last 4 h highlighted. Same kind of T insertion in both."""
    segs, _ = div_segments('SR', 40, seed=7)
    times, frames, line, birth = lineage('plant1')
    tl = times[-1]; lab = frames[tl]['lab']
    fig, ax = figure(1, 2, 2.35)
    a = ax[0]; schematic(a); draw_square(a)
    walls(a, segs[:-1], widths=width_by_birth(len(segs))[:-1])
    s = segs[-1]
    a.plot([s[0], s[2]], [s[1], s[3]], color=RED, lw=1.8, solid_capstyle='round', zorder=4)
    a.plot([s[0], s[2]], [s[1], s[3]], 'o', ms=3.2, mfc='white', mec=RED, mew=1.0, zorder=5)
    a.set_xlim(-0.03, 1.03); a.set_ylim(-0.03, 1.03)
    a.set_title('a cell of a partition (Cowan)', pad=3)
    panel(a, 'A', x=0.0)
    a = ax[1]
    ys, xs = np.nonzero(lab > 0); cy, cx = int(np.median(ys)), int(np.median(xs)); R = 110
    W_ = _wall_segments(frames[tl]['E'])
    old = [p for ab, p in W_ if birth.get(line.get((tl, ab))) != tl]
    new = [p for ab, p in W_ if birth.get(line.get((tl, ab))) == tl]
    a.imshow(lab > 0, cmap='Greys', vmin=0, vmax=8, interpolation='nearest')
    a.add_collection(LineCollection(old, colors=INK, linewidths=0.6))
    a.add_collection(LineCollection(new, colors=RED, linewidths=1.6))
    a.set_xlim(cx - R, cx + R); a.set_ylim(cy + R, cy - R); schematic(a)
    a.set_title(f'a cell of a meristem (L1, {tl} h)', pad=3)
    panel(a, 'B', x=0.0)
    return save(fig, 'ch18_twosenses'), dict(new_walls_last_interval=len(new))


def _convex_cell():
    ang = np.radians([8, 70, 128, 196, 262, 318])
    rad = np.array([1.0, 0.82, 0.95, 1.05, 0.9, 0.98])
    P = np.c_[1.25 * rad * np.cos(ang), 0.78 * rad * np.sin(ang)]
    return P


def _centroid(P):
    x, y = P[:, 0], P[:, 1]; x1, y1 = np.roll(x, -1), np.roll(y, -1)
    cr = x * y1 - x1 * y; A = cr.sum() / 2
    return np.array([((x + x1) * cr).sum(), ((y + y1) * cr).sum()]) / (6 * A)


def _chord(P, c, phi):
    d = np.array([np.cos(phi), np.sin(phi)]); hits = []
    n = len(P)
    for i in range(n):
        p, q = P[i], P[(i + 1) % n]; e = q - p
        M = np.array([d, -e]).T
        if abs(np.linalg.det(M)) < 1e-12:
            continue
        s, u = np.linalg.solve(M, p - c)
        if 0 <= u <= 1:
            hits.append((s, i, c + s * d))
    hits.sort()
    return hits[0], hits[-1]


def _shortest(P, c, K=180):
    best = None
    for phi in np.linspace(0, np.pi, K, endpoint=False):
        a, b = _chord(P, c, phi); L = abs(b[0] - a[0])
        if best is None or L < best[0]:
            best = (L, phi, a, b)
    return best


def ch18_platestep():
    """Schematic: a plant cell divides by one step of Cowan's process (cell plate growth)."""
    P = _convex_cell(); c = _centroid(P); L, phi, a, b = _shortest(P, c)
    A, B = a[2], b[2]
    fig, ax = figure(1, 4, 1.45)
    titles = ['mother cell', 'cell plate grows', 'plate fuses: two T', 'junctions relax: Y']
    for k, axk in enumerate(ax):
        schematic(axk)
        poly = np.vstack([P, P[:1]])
        if k < 3:
            axk.plot(poly[:, 0], poly[:, 1], color=INK, lw=1.4, solid_joinstyle='round')
        axk.set_title(titles[k], pad=2, fontsize=7.5)
        axk.set_xlim(-1.45, 1.45); axk.set_ylim(-0.95, 0.95)
    ax[0].plot(*c, 'o', ms=3.5, color=RED)
    ax[0].plot([A[0], B[0]], [A[1], B[1]], ls=':', color=MUTED, lw=0.9)
    ax[0].text(c[0] + 0.1, c[1] - 0.05, 'division\nsite', fontsize=6.5, color=RED, va='top')
    for f, st in [(0.25, '-'), (0.55, '-')]:
        p0, p1 = c + f * (A - c), c + f * (B - c)
        ax[1].plot([p0[0], p1[0]], [p0[1], p1[1]], color=RED, lw=1.6 if f > 0.5 else 1.0,
                   alpha=1.0 if f > 0.5 else 0.5, solid_capstyle='round')
    for E_ in (A, B):
        v = E_ - c; v = v / np.linalg.norm(v)
        p = c + 0.6 * (E_ - c)
        ax[1].annotate('', xy=p + 0.2 * v, xytext=p, arrowprops=dict(arrowstyle='->', color=RED, lw=0.8))
    ax[2].plot([A[0], B[0]], [A[1], B[1]], color=RED, lw=1.6, solid_capstyle='round')
    ax[2].plot([A[0], B[0]], [A[1], B[1]], 'o', ms=3, mfc='white', mec=INK, mew=0.8)
    # relaxed: move junction points inward along the new wall (host walls bend), schematic
    Q = [p.copy() for p in P]
    ia, ib = a[1], b[1]
    shift = 0.16
    Ar = A + shift * (c - A) / np.linalg.norm(c - A); Br = B + shift * (c - B) / np.linalg.norm(c - B)
    poly = []
    n = len(P)
    for i in range(n):
        poly.append(P[i])
        if i == ia:
            poly.append(Ar)
        if i == ib:
            poly.append(Br)
    poly = np.array(poly + [poly[0]])
    ax[3].plot(poly[:, 0], poly[:, 1], color=INK, lw=1.4, solid_joinstyle='round')
    for E_, Er in ((A, Ar), (B, Br)):     # neighbouring walls outside, continuing the host line
        v = Er - c; v = v / np.linalg.norm(v)
        ax[3].plot([Er[0], Er[0] + 0.25 * v[0]], [Er[1], Er[1] + 0.25 * v[1]], color=INK, lw=1.0)
    for E_ in (A, B):
        v = E_ - c; v = v / np.linalg.norm(v)
        ax[2].plot([E_[0], E_[0] + 0.25 * v[0]], [E_[1], E_[1] + 0.25 * v[1]], color=INK, lw=1.0)
    ax[3].plot([Ar[0], Br[0]], [Ar[1], Br[1]], color=RED, lw=1.6, solid_capstyle='round')
    for k, s in enumerate('ABCD'):
        panel(ax[k], s, x=0.0, y=1.0)
    return save(fig, 'ch18_platestep'), None


def ch18_lineage():
    """Wall lines through three time points of one patch (plant 1)."""
    times, frames, line, birth = lineage('plant1')
    tsel = [times[3], times[len(times) // 2], times[-1]]
    lab = frames[tsel[0]]['lab']; ys, xs = np.nonzero(lab > 0)
    cy0, cx0 = np.median(ys), np.median(xs); R = 70
    # lines born before the first panel, near the centre, coloured; panels follow their centroid
    cand = {}
    for ab, p in _wall_segments(frames[tsel[0]]['E']):
        lid = line.get((tsel[0], ab)); b = birth.get(lid)
        if isinstance(b, int) and np.hypot(p[:, 0].mean() - cx0, p[:, 1].mean() - cy0) < 0.9 * R:
            cand.setdefault(lid, []).append(p)
    chosen = sorted(cand, key=lambda l: np.hypot(np.vstack(cand[l])[:, 0].mean() - cx0,
                                                  np.vstack(cand[l])[:, 1].mean() - cy0))[:6]
    col = {l: C[i] for i, l in enumerate(chosen)}
    fig, ax = figure(1, 3, 1.75)
    for k, t in enumerate(tsel):
        a = ax[k]; schematic(a)
        a.imshow(frames[t]['lab'] > 0, cmap='Greys', vmin=0, vmax=8, interpolation='nearest')
        segs = _wall_segments(frames[t]['E'])
        grey = [p for ab, p in segs if line.get((t, ab)) not in col]
        a.add_collection(LineCollection(grey, colors='#9a9a98', linewidths=0.5))
        pts = []
        for ab, p in segs:
            l = line.get((t, ab))
            if l in col:
                a.plot(p[:, 0], p[:, 1], color=col[l], lw=1.7, solid_capstyle='round'); pts.append(p)
        cx, cy = (np.vstack(pts).mean(0) if pts else (cx0, cy0))
        a.set_xlim(cx - R, cx + R); a.set_ylim(cy + R, cy - R)
        a.set_title(f'{t} h', pad=2)
        panel(a, 'ABC'[k], x=0.0, y=1.0)
    return save(fig, 'ch18_lineage'), dict(times=tsel, lines=len(chosen))


def ch18_wallmap():
    """Wall birth maps of two shoot meristems at full width."""
    import meristem
    fig, ax = figure(1, 2, 2.6)
    info = {}
    for k, plant in enumerate(['plant1', 'plant4']):
        out = meristem.run(plant, keep_last=True)
        tl = out['times'][-1]; lb = out['last_birth']; lab = out['last_lab']
        old, new, nb = [], [], []
        for u, v, pts, ab in out['last_E']:
            if ab[0] == 0:
                continue
            seg = np.asarray(pts, float)[:, ::-1]; b = lb.get(ab, 'unknown')
            if isinstance(b, int):
                new.append(seg); nb.append(b)
            else:
                old.append(seg)
        a = ax[k]; schematic(a)
        a.imshow(lab > 0, cmap='Greys', vmin=0, vmax=8, interpolation='nearest')
        a.add_collection(LineCollection(old, colors='#a8a8a5', linewidths=0.45))
        lc = LineCollection(new, array=np.array(nb, float), cmap=BLUES, linewidths=1.0)
        lc.set_clim(0, tl); a.add_collection(lc)
        ys, xs = np.nonzero(lab > 0)
        a.set_xlim(xs.min() - 4, xs.max() + 4); a.set_ylim(ys.max() + 4, ys.min() - 4)
        a.set_title(f'plant {plant[5:]}, {tl} h', pad=2)
        panel(a, 'AB'[k], x=0.0, y=1.0)
        info[plant] = dict(t_last=tl, walls=len(old) + len(new), dated=len(new),
                           cells=int(len(np.unique(lab)) - 1))
    cb = fig.colorbar(lc, ax=ax, fraction=0.03, pad=0.01, shrink=0.8)
    cb.set_label('birth time (h)'); cb.outline.set_linewidth(0.4)
    return save(fig, 'ch18_wallmap'), info


def ch18_cornercut():
    """A: schematic, Errera cut vs corner cut on one cell. B: corner-cut census."""
    P = _convex_cell(); c = _centroid(P); L, phi, a, b = _shortest(P, c)
    fig = plt.figure(figsize=(W, 2.0), layout='constrained')
    gs = fig.add_gridspec(1, 3, width_ratios=[1, 1, 1.5])
    for k, lab_ in enumerate(['Errera-like cut', 'corner cut']):
        ax = fig.add_subplot(gs[k]); schematic(ax)
        poly = np.vstack([P, P[:1]])
        ax.plot(poly[:, 0], poly[:, 1], color=INK, lw=1.3, solid_joinstyle='round')
        if k == 0:
            A, B = a[2], b[2]; hosts = [a[1], b[1]]
        else:
            i = 1; v = P[i]; A = v + 0.45 * (P[0] - v); B = v + 0.5 * (P[2] - v); hosts = [0, 1]
        for h in hosts:
            p, q = P[h], P[(h + 1) % len(P)]
            ax.plot([p[0], q[0]], [p[1], q[1]], color=C[0], lw=2.6, alpha=0.45, solid_capstyle='round')
        ax.plot([A[0], B[0]], [A[1], B[1]], color=RED, lw=1.6, solid_capstyle='round')
        if k == 0:
            ax.plot(*c, 'o', ms=2.5, color=RED)
        ax.set_title(lab_, pad=2, fontsize=7.5)
        ax.text(0.5, -0.04, 'hosts not adjacent' if k == 0 else 'hosts adjacent', transform=ax.transAxes,
                ha='center', va='top', fontsize=6.5, color=MUTED)
        ax.set_xlim(-1.45, 1.45); ax.set_ylim(-0.95, 0.95)
        panel(ax, 'AB'[k], x=0.0, y=1.0)
    ax = fig.add_subplot(gs[2])
    shoot_n = 0; shoot_c = 0
    for f in sorted(glob.glob(os.path.join(RES, 'meristem_plant*.json'))):
        dv = [x for x in json.load(open(f))['divs'] if x['corner'] is not None]
        shoot_n += len(dv); shoot_c += sum(x['corner'] for x in dv)
    pr = jl('plant_predictions_N2000.json')
    fl_n, fl_c = 252, 4      # results/refahi.txt: corner-decidable two-daughter divisions, corner cuts
    vals = [(f'shoot\n{shoot_c}/{shoot_n}', shoot_c / shoot_n, 3.0 / shoot_n, INK),
            (f'flower\n{fl_c}/{fl_n}', fl_c / fl_n, math.sqrt(fl_c / fl_n * (1 - fl_c / fl_n) / fl_n), INK),
            ('Errera\nmodel', pr['plant (errera+relax, size pick)']['corner_cut'], 0, C[4]),
            ('random\ncuts', pr['SR (no relax)']['corner_cut'], 0, C[0])]
    x = np.arange(len(vals))
    for i, (lb_, v, e, col) in enumerate(vals):
        ax.bar(i, v, 0.55, color=col, edgecolor=col)
        if i == 0:
            ax.errorbar(i, 0, yerr=[[0], [e]], color=MUTED, capsize=2, lw=0.8)
            ax.text(i, e + 0.006, f'0%\n(<{100 * e:.2f}%)', ha='center', fontsize=6, color=INK)
            continue
        if e > 0:
            ax.errorbar(i, v, yerr=e, color=MUTED, capsize=2, lw=0.8)
        ax.text(i, v + 0.008 + e, f'{100 * v:.1f}%', ha='center', fontsize=6.5)
    ax.set_xticks(x); ax.set_xticklabels([v[0] for v in vals], fontsize=6.5)
    ax.set_ylabel('fraction of corner cuts'); ax.set_ylim(0, 0.26)
    panel(ax, 'C', x=-0.2, y=1.0)
    return save(fig, 'ch18_cornercut'), dict(shoot=(shoot_c, shoot_n), flower=(fl_c, fl_n),
                                             random=pr['SR (no relax)']['corner_cut'])


def ch18_forcebalance():
    """A: junction force balance for three initial tensions (schematic). B: theta(t0); C: theta(age)
    under local balance with T(a) of Eq. (18.2), t0 = 0.7, tau = 36 h."""
    fig = plt.figure(figsize=(W, 1.9), layout='constrained')
    gs = fig.add_gridspec(1, 3, width_ratios=[2.0, 1, 1])
    ax = fig.add_subplot(gs[0]); schematic(ax)
    for k, t0 in enumerate([0.0, 0.7, 1.0]):
        x0 = 2.4 * k; th = 2 * math.acos(t0 / 2); h = th / 2
        for s in (-1, 1):            # host pieces
            ax.plot([x0, x0 + s * math.sin(h)], [0, -math.cos(h) * -1 * 0 + math.cos(h)], color=INK, lw=1.4)
        ax.plot([x0, x0], [0, -0.9], color=RED, lw=1.0 + 1.2 * t0 + 0.2)
        for s in (-1, 1):
            ax.annotate('', xy=(x0 + 0.62 * s * math.sin(h), 0.62 * math.cos(h)), xytext=(x0, 0),
                        arrowprops=dict(arrowstyle='->', color=MUTED, lw=0.7))
        if t0 > 0:
            ax.annotate('', xy=(x0, -0.62 * t0), xytext=(x0, 0),
                        arrowprops=dict(arrowstyle='->', color=RED, lw=0.7))
        ax.text(x0, -1.15, f'$t_0={t0:g}$\n$\\theta={math.degrees(th):.0f}^\\circ$', ha='center', va='top', fontsize=7)
    ax.set_xlim(-1.2, 6.0); ax.set_ylim(-1.75, 1.15)
    ax.set_title('force balance (schematic)', pad=2, fontsize=7.5)
    panel(ax, 'A', x=0.0, y=1.0)
    ax = fig.add_subplot(gs[1])
    t = np.linspace(0, 1, 101); ax.plot(t, np.degrees(2 * np.arccos(t / 2)), color=C[0])
    for t0 in (0, 0.7, 1):
        ax.plot(t0, math.degrees(2 * math.acos(t0 / 2)), 'o', color=C[0], ms=3.5)
    ax.set_xlabel('new-wall tension $t_0$'); ax.set_ylabel(r'$\theta$ (deg)'); ax.set_ylim(115, 185)
    panel(ax, 'B')
    ax = fig.add_subplot(gs[2])
    a = np.linspace(0, 100, 201); T = 1 - 0.3 * np.exp(-a / 36)
    ax.plot(a, np.degrees(2 * np.arccos(T / 2)), color=C[0])
    ax.axhline(120, color=MUTED, lw=0.6, ls=':')
    ax.set_xlabel('wall age (h)'); ax.set_ylabel(r'$\theta$ (deg)'); ax.set_ylim(115, 145)
    panel(ax, 'C')
    return save(fig, 'ch18_forcebalance'), None


def ch18_angles():
    """A: junction angle against age, data and model. B: rms landscape of the tension fit."""
    rel = []
    for f in sorted(glob.glob(os.path.join(RES, 'meristem_plant*.json'))):
        rel += json.load(open(f))['relax']
    rel = np.array(rel); ages = np.arange(0, 40, 4)
    med = [np.median(rel[rel[:, 0] == a_, 1]) for a_ in ages]
    q1 = [np.percentile(rel[rel[:, 0] == a_, 1], 25) for a_ in ages]
    q3 = [np.percentile(rel[rel[:, 0] == a_, 1], 75) for a_ in ages]
    fit = jl('fit_tension.json')
    rf = np.array(jl('refahi_stats.json')['ang'])
    eb = [0, 8, 16, 24, 36, 48, 72, 120]; xc = []; mr = []
    for lo, hi in zip(eb[:-1], eb[1:]):
        s_ = (rf[:, 0] >= lo) & (rf[:, 0] < hi); xc.append(0.5 * (lo + hi)); mr.append(np.median(rf[s_, 1]))
    rm = jl('refahi_model.json')['relaxed K=20']['angle']
    fig = plt.figure(figsize=(W, 2.3), layout='constrained')
    gs = fig.add_gridspec(1, 2, width_ratios=[1.55, 1])
    a = fig.add_subplot(gs[0])
    a.fill_between(ages + 2, q1, q3, color='#ececea', lw=0, label='shoot, quartiles')
    a.plot(ages + 2, med, 'o', color=INK, ms=3.5, label='shoot, medians (6 plants)')
    for (t0, tau), col, ls in [((0.6, 24), C[0], '-'), ((0.75, 48), C[2], '--')]:
        r = [x for x in fit if x['t0'] == t0 and x['tau_h'] == tau][0]
        a.plot(ages + 2, r['curve'], ls=ls, color=col, label=rf'model, $t_0={t0}$, $\tau={tau}$ h')
    a.plot(xc, mr, 'D', mfc='white', mec=INK, ms=3.8, label='flower, medians (6 films)')
    a.plot(xc, list(rm.values()), ':', color=C[1], lw=1.3, label=r'model, $t_0=0.7$, $\tau=36$ h, $T_{cc}=31$ h')
    a.axhline(120, color=MUTED, lw=0.6, ls=':'); a.text(1, 121, 'Y', fontsize=6.5, color=MUTED)
    a.legend(loc='upper right', fontsize=5.8, handlelength=2.2)
    a.set_xlabel('wall age (h)'); a.set_ylabel(r'junction angle $\theta$ (deg)')
    a.set_xlim(0, 100); a.set_ylim(115, 160)
    panel(a, 'A', x=-0.12)
    a = fig.add_subplot(gs[1])
    t0s = sorted({x['t0'] for x in fit}); taus = sorted({x['tau_h'] for x in fit})
    M = np.array([[[x['rms'] for x in fit if x['t0'] == t0 and x['tau_h'] == tau][0] for tau in taus] for t0 in t0s])
    im = a.imshow(M, cmap=LinearSegmentedColormap.from_list('r', ['#0d366b', '#2a78d6', '#b7d3f6', '#f4f4f1']),
                  vmin=1.5, vmax=14, origin='lower', aspect='auto')
    for i in range(len(t0s)):
        for j in range(len(taus)):
            a.text(j, i, f'{M[i, j]:.1f}', ha='center', va='center', fontsize=6.5,
                   color='white' if M[i, j] < 4 else INK)
    a.set_xticks(range(len(taus))); a.set_xticklabels([f'{t}' for t in taus])
    a.set_yticks(range(len(t0s))); a.set_yticklabels([f'{t}' for t in t0s])
    a.set_xlabel(r'maturation time $\tau$ (h)'); a.set_ylabel('initial tension $t_0$')
    a.set_title(r'rms deviation (deg)', pad=2, fontsize=7)
    for s in a.spines.values():
        s.set_visible(False)
    panel(a, 'B', x=-0.3)
    return save(fig, 'ch18_angles'), dict(shoot_medians=np.round(med, 1).tolist(), flower=np.round(mr, 1).tolist())


def ch18_sides():
    """Side distributions: shoot meristems against three division models."""
    mt = jl('meristem_topo.json'); pr = jl('plant_predictions_N2000.json')
    n = np.arange(3, 11); wt = np.array([mt[p]['nPn'] for p in mt])
    Pd = np.array([[mt[p]['Pn'][str(k)] for k in n] for p in mt]); Pm = (Pd * wt[:, None]).sum(0) / wt.sum()
    fig, ax = figure(1, 1, 1.9)
    w = 0.2
    ax.bar(n - 1.5 * w, Pm, w, color=INK, label=f'shoot meristems ({wt.sum()} cells)')
    series = [('errera, no relax', 'Errera division', C[4], None),
              ('plant (errera+relax, size pick)', 'Errera + tension maturation', C[0], '////'),
              ('SR (no relax)', 'random cuts', LIGHT, None)]
    for i, (k, lab_, col, hatch) in enumerate(series):
        ax.bar(n + (i - 0.5) * w, [pr[k]['Pn'][str(x)] for x in n], w, color=col, hatch=hatch,
               edgecolor='white' if hatch else col, lw=0, label=lab_)
    ax.set_xticks(n); ax.set_xlabel('number of sides $n$ (neighbour count)'); ax.set_ylabel('$P(n)$')
    ax.legend(loc='upper right')
    return save(fig, 'ch18_sides'), dict(Pn=np.round(Pm, 3).tolist(), n=int(wt.sum()))


def ch18_linked():
    """A, B: schematic of a new wall whose hosts are linked or not. C: the flower test, binomial
    probabilities of the number of linked hosts in 47 divisions under the two models."""
    from scipy.stats import binom
    st = jl('refahi_stats.json'); lk = np.array(st['linked']); N = len(lk); k = int(lk.sum())
    m = jl('refahi_model.json'); pr = m['relaxed K=20']['linked']; pu = m['unrelaxed']['linked']
    fig = plt.figure(figsize=(W, 2.0), layout='constrained')
    gs = fig.add_gridspec(1, 3, width_ratios=[1, 1, 1.7])
    for j, linked in enumerate([True, False]):
        ax = fig.add_subplot(gs[j]); schematic(ax)
        # two host walls; in the linked case they meet at a junction (a triangle closes)
        if linked:
            h1 = np.array([[0, 0], [2, 1.2]]); h2 = np.array([[0, 0], [2, -1.2]])
            ax.plot(*h1.T, color=C[0], lw=2.2); ax.plot(*h2.T, color=C[0], lw=2.2)
            ax.plot(0, 0, 'o', ms=3, color=C[0])
            p, q = h1[0] + 0.7 * (h1[1] - h1[0]), h2[0] + 0.7 * (h2[1] - h2[0])
            ax.text(-0.15, 0, 'hosts\ntouch', ha='right', va='center', fontsize=6.5, color=C[0])
        else:
            h1 = np.array([[0.1, 1.0], [2.1, 1.0]]); h2 = np.array([[0.1, -1.0], [2.1, -1.0]])
            ax.plot(*h1.T, color=C[0], lw=2.2); ax.plot(*h2.T, color=C[0], lw=2.2)
            p, q = np.array([1.3, 1.0]), np.array([1.3, -1.0])
            ax.text(1.1, 0, 'hosts\napart', ha='right', va='center', fontsize=6.5, color=C[0])
        ax.plot([p[0], q[0]], [p[1], q[1]], color=RED, lw=1.6)
        ax.set_xlim(-0.9, 2.4); ax.set_ylim(-1.5, 1.5)
        ax.set_title('linked hosts' if linked else 'unlinked hosts', pad=2, fontsize=7.5)
        panel(ax, 'AB'[j], x=0.0, y=1.0)
    ax = fig.add_subplot(gs[2])
    kk = np.arange(0, 21)
    ax.bar(kk - 0.2, binom.pmf(kk, N, pr), 0.4, color=C[0], label=f'relaxed model, $\\phi={pr:.2f}$')
    ax.bar(kk + 0.2, binom.pmf(kk, N, pu), 0.4, color=C[4], label=f'unrelaxed, $\\phi={pu:.3f}$')
    ax.axvline(k, color=INK, lw=1.0); ax.text(k + 0.4, 0.55, f'flowers:\n{k} of {N}', fontsize=6.5)
    ax.set_xlabel(f'divisions with linked hosts (of {N})'); ax.set_ylabel('probability')
    ax.set_ylim(0, 0.95); ax.legend(loc='upper right', fontsize=6)
    panel(ax, 'C', x=-0.15, y=1.0)
    return save(fig, 'ch18_linked'), dict(k=k, N=N, p_le_k_relaxed=float(binom.cdf(k, N, pr)),
                                          p_ge_k_unrelaxed=float(binom.sf(k - 1, N, pu)))


# ============================================================ Ch. 19
def _vein_sample(f):
    d = np.load(f)
    X = d['n_node_X_pix']; Y = d['n_node_Y_pix']; ids = d['n_node_ID'].astype(int)
    pos = {i: (x, y) for i, x, y in zip(ids, X, Y)}
    n1 = d['e_EndNodes_1'].astype(int); n2 = d['e_EndNodes_2'].astype(int); Wd = d['e_Width']
    segs = []; ws = []
    for a, b, w in zip(n1, n2, Wd):
        if a in pos and b in pos and a != b:
            segs.append((pos[a], pos[b])); ws.append(w)
    return segs, np.array(ws)


def ch19_veins():
    """A: one LeafVeinCNN vein graph, line width proportional to vein width. B: zoom."""
    files = sorted(glob.glob(os.path.join(BIO, 'data', 'venation', '*.npz')))
    f = files[0]; segs, ws = _vein_sample(f)
    allxy = np.array([p for s in segs for p in s])
    x0, y0 = allxy.min(0); x1, y1 = allxy.max(0)
    fig, ax = figure(1, 2, 2.4)
    lw = 0.15 + 2.2 * (ws / np.percentile(ws, 99)) ** 1.0
    for k, a in enumerate(ax):
        schematic(a)
        a.add_collection(LineCollection(segs, linewidths=lw * (0.4 if k == 0 else 2.6), colors=INK,
                                        capstyle='round'))
        a.invert_yaxis()
    ax[0].set_xlim(x0, x1); ax[0].set_ylim(y1, y0)
    cx, cy = x0 + 0.42 * (x1 - x0), y0 + 0.45 * (y1 - y0); R = 0.11 * (x1 - x0)
    ax[1].set_xlim(cx - R, cx + R); ax[1].set_ylim(cy + R, cy - R)
    ax[0].plot([cx - R, cx + R, cx + R, cx - R, cx - R], [cy - R, cy - R, cy + R, cy + R, cy - R], color=RED, lw=1.3, zorder=6,
               path_effects=[__import__('matplotlib.patheffects', fromlist=['x']).withStroke(linewidth=2.6, foreground='white')])
    ax[0].set_title(os.path.basename(f).split('-CLAHE')[0] + ' (about 1 cm$^2$)', pad=2, fontsize=7)
    ax[1].set_title('zoom: thin veins end on thicker ones', pad=2, fontsize=7)
    panel(ax[0], 'A', x=0.0, y=1.0); panel(ax[1], 'B', x=0.0, y=1.0)
    return save(fig, 'ch19_veins'), dict(sample=os.path.basename(f), edges=len(segs))


def _vein_junctions():
    files = sorted(glob.glob(os.path.join(BIO, 'data', 'venation', '*.npz')))
    rows = []
    for f in files:
        d = np.load(f); n1 = d['e_EndNodes_1'].astype(int) - 1; n2 = d['e_EndNodes_2'].astype(int) - 1
        bnd = (d['e_Ai'] == 0) | (d['e_Aj'] == 0); typ = d['e_Type']; Wd = d['e_Width']

        def u(a):
            a = np.radians(a); return np.c_[-np.sin(a), np.cos(a)]
        ui = u(d['e_Or_ij']); uj = u(d['e_Or_ji']); arms = {}
        for e in range(len(n1)):
            if n1[e] == n2[e]:
                continue
            arms.setdefault(n1[e], []).append((e, ui[e])); arms.setdefault(n2[e], []).append((e, uj[e]))
        for j, a in arms.items():
            if len(a) != 3:
                continue
            es = [x[0] for x in a]
            if bnd[es].any() or not typ[es].all():
                continue
            Vd = np.array([x[1] for x in a]); Cm = Vd @ Vd.T; iu = np.triu_indices(3, 1)
            p = np.argmin(Cm[iu]); ang = np.degrees(np.arccos(np.clip(Cm[iu][p], -1, 1)))
            stem = 3 - iu[0][p] - iu[1][p]
            thin = Wd[es[stem]] <= min(Wd[es[iu[0][p]]], Wd[es[iu[1][p]]])
            rows.append((ang, thin))
    return np.array(rows, float)


def ch19_thickness():
    """A: largest arm angle at interior three-way junctions. B: fraction of junctions whose stem
    (arm opposite the largest angle) is the thinnest arm, by largest angle."""
    R = _vein_junctions(); ang, thin = R[:, 0], R[:, 1]
    fig, ax = figure(1, 2, 1.95)
    a = ax[0]
    a.hist(ang, bins=np.arange(120, 181, 4), color=C[0], edgecolor='white', lw=0.4)
    a.axvline(180, color=INK, lw=0.6); a.axvline(120, color=MUTED, lw=0.6, ls=':')
    a.text(122, a.get_ylim()[1] * 0.92, 'Y', fontsize=7, color=MUTED); a.text(174, a.get_ylim()[1] * 0.92, 'T', fontsize=7)
    a.set_xlabel('largest angle between arms (deg)'); a.set_ylabel('junctions')
    panel(a, 'A')
    a = ax[1]
    bins = np.array([120, 135, 145, 155, 165, 181]); xc = []; fr = []; er = []
    for lo, hi in zip(bins[:-1], bins[1:]):
        s = (ang >= lo) & (ang < hi); p = thin[s].mean(); xc.append(0.5 * (lo + min(hi, 180)))
        fr.append(p); er.append(math.sqrt(p * (1 - p) / s.sum()))
    a.errorbar(xc, fr, yerr=er, fmt='o-', color=C[0], ms=3.5, capsize=2)
    a.axhline(1 / 3, color=MUTED, lw=0.7, ls='--'); a.text(150, 1 / 3 - 0.09, 'widths unrelated\nto geometry', fontsize=6.5, color=MUTED, ha='center')
    a.set_xlabel('largest angle between arms (deg)'); a.set_ylabel('stem is the thinnest arm'); a.set_ylim(0, 1)
    panel(a, 'B')
    return save(fig, 'ch19_thickness'), dict(n=len(ang), thin_all=float(thin.mean()),
                                             bins=bins.tolist(), frac=np.round(fr, 3).tolist())


def ch19_loops():
    """A: hierarchical loop decomposition of a small SR division (schematic from a real run):
    walls numbered by merging order (thinnest = youngest first). B: smaller-part fraction at mergers."""
    best = None
    for sd in range(40):                      # a realization whose walls are all long enough to label
        sg, _ = div_segments('SR', 9, seed=sd)
        m = min(math.hypot(x[2] - x[0], x[3] - x[1]) for x in sg)
        if best is None or m > best[0]:
            best = (m, sg)
    segs = best[1]
    sp = np.load(os.path.join(RES, 'venation_pool.npz'))['split']
    nul = dict(np.load(os.path.join(BIO, 'figs', 'cache_hld_null.npz')))
    fig = plt.figure(figsize=(W, 2.1), layout='constrained')
    gs = fig.add_gridspec(1, 2, width_ratios=[1, 1.6])
    a = fig.add_subplot(gs[0]); schematic(a); draw_square(a)
    wd = width_by_birth(len(segs), w0=2.4, w1=0.6)
    walls(a, segs, widths=wd)
    for i, s in enumerate(segs):
        m = ((s[0] + s[2]) / 2, (s[1] + s[3]) / 2)
        a.text(m[0], m[1], str(len(segs) - i), fontsize=6, ha='center', va='center', color=RED,
               bbox=dict(boxstyle='circle,pad=0.12', fc='white', ec=RED, lw=0.5))
    a.set_xlim(-0.03, 1.03); a.set_ylim(-0.03, 1.03)
    a.set_title('merge order', pad=2, fontsize=7.5)
    panel(a, 'A', x=0.0, y=1.0)
    a = fig.add_subplot(gs[1]); bins = np.linspace(0, 0.5, 11); c = 0.5 * (bins[1:] + bins[:-1])
    for arr, lab_, col, ls, mk in [(sp, 'leaves (44)', INK, '-', 'o'),
                                   (nul['sr'], 'division, birth-ordered widths', C[0], '-', 's'),
                                   (nul['srnoise'], 'division, noisy widths', C[0], '--', '^'),
                                   (nul['voronoi'], 'Voronoi, random widths', C[1], '-.', 'D')]:
        h, _ = np.histogram(arr, bins=bins, density=True)
        a.plot(c, h, ls=ls, color=col, marker=mk, ms=3, label=lab_)
    a.axhline(2, color=MUTED, lw=0.5, ls=':')
    a.set_xlabel(r'smaller-part fraction $\min(A_1,A_2)/(A_1+A_2)$'); a.set_ylabel('density'); a.set_ylim(0, 4.6)
    a.legend(loc='upper left', fontsize=6)
    panel(a, 'B', x=-0.12, y=1.0)
    return save(fig, 'ch19_loops'), dict(mean_leaves=float(sp.mean()))


def ch19_actin():
    """A: BioSR cell 11, image and skeleton with junction classes (pipeline overlay, bitmap).
    B: junction census of the 51 cells against the validation ranges of the pipeline."""
    import matplotlib.image as mpimg
    img = mpimg.imread(os.path.join(RES, 'overlay_Cell_011.png'))
    b = jl('biosr_summary.json')['agg']; v = jl('pipeline_validation.json')
    groups = {'partitions': [k for k in v if k.startswith(('SR', 'Gilbert'))],
              'crossing rods': [k for k in v if k.startswith('Mikado')]}
    fig = plt.figure(figsize=(W, 3.5), layout='constrained')
    gs = fig.add_gridspec(2, 2, height_ratios=[1.45, 1])
    a = fig.add_subplot(gs[0, :]); a.imshow(img, interpolation='lanczos'); a.axis('off')
    panel(a, 'A', x=0.0, y=1.0)
    for j, (key, lab_, act) in enumerate([('T_frac', 'T share of three-arm junctions', b['T_frac']),
                                          ('X_per_junction', 'four-way crossings per junction', b['X_per_junction'])]):
        a = fig.add_subplot(gs[1, j])
        rows = [('actin\n(51 cells)', [act], INK)]
        for g, col in [('partitions', C[0]), ('crossing rods', C[1])]:
            rows.append((g.replace(' ', '\n'), [v[k][key] for k in groups[g]], col))
        for i, (lb_, vals, col) in enumerate(rows):
            lo, hi = min(vals), max(vals)
            a.plot([i, i], [lo, hi], color=col, lw=5, solid_capstyle='butt')
            a.plot([i] * len(vals), vals, 'o', color=col, ms=3, mfc='white')
        a.set_xticks(range(len(rows))); a.set_xticklabels([r[0] for r in rows], fontsize=6.5)
        a.set_xlim(-0.6, len(rows) - 0.4); a.set_ylabel(lab_, fontsize=7)
        a.set_ylim(0, 1.0 if key == 'T_frac' else 0.4)
        panel(a, 'BC'[j], x=-0.25, y=1.0)
    out = {k: (round(v[k]['T_frac'], 3), round(v[k]['X_per_junction'], 3)) for k in v}
    return save(fig, 'ch19_actin'), dict(actin=(round(b['T_frac'], 3), round(b['X_per_junction'], 3)), validation=out)


# ============================================================ Ch. 20
def ch20_recipe():
    """Diagram: the four choices of a rule (and mechanics after division) and what each sets."""
    fig, ax = figure(1, 1, 3.3); ax.axis('off'); ax.set_xlim(0, 10); ax.set_ylim(0, 10)
    left = [('selection', 9.0), ('position', 7.0), ('angle', 5.0), ('split ratio\nand side', 3.0),
            ('mechanics\nafter division', 1.0)]
    right = [('law of areas, cell tree', 9.6), ('tree balance, slivers', 8.5),
             ('corner cuts, triangles,\nclustering', 7.3), ('cell shape, long spans', 6.0),
             ('index and bandwidth', 4.9), ('order (Bragg peaks)', 3.8), ('alignment, spanning lines', 2.8),
             ('stretching or bending', 1.9), ('junction angles,\nplant clustering', 0.7)]
    shared = ('fixed across rules:  $\\langle n\\rangle=4$,  $p_k\\sim k^{-3}$,  $h/t\\to U^2$', 9.95)
    LB = {}
    for t, y in left:
        ax.text(1.4, y, t, ha='center', va='center', fontsize=7.5,
                bbox=dict(boxstyle='round,pad=0.35', fc='white', ec=INK, lw=0.7)); LB[t] = y
    RB = {}
    for t, y in right:
        ax.text(7.7, y, t, ha='center', va='center', fontsize=7,
                bbox=dict(boxstyle='round,pad=0.3', fc='#f4f4f1', ec=MUTED, lw=0.5)); RB[t] = y
    ax.text(5.0, -0.25, shared[0], ha='center', va='center', fontsize=7, color=MUTED)
    links = [('selection', 'law of areas, cell tree', 0), ('position', 'tree balance, slivers', 1),
             ('position', 'corner cuts, triangles,\nclustering', 1), ('angle', 'corner cuts, triangles,\nclustering', 2),
             ('angle', 'cell shape, long spans', 2), ('angle', 'index and bandwidth', 2),
             ('split ratio\nand side', 'order (Bragg peaks)', 3), ('split ratio\nand side', 'alignment, spanning lines', 3),
             ('split ratio\nand side', 'stretching or bending', 3), ('selection', 'tree balance, slivers', 0),
             ('mechanics\nafter division', 'junction angles,\nplant clustering', 4)]
    for l, r, k in links:
        ax.annotate('', xy=(6.3, RB[r]), xytext=(2.6, LB[l]),
                    arrowprops=dict(arrowstyle='-|>', color=C[k], lw=0.9, ls=LS[k] if k < 4 else '-',
                                    shrinkA=2, shrinkB=2, mutation_scale=6))
    ax.text(1.4, 10.2, 'choice', ha='center', fontsize=8, fontweight='bold')
    ax.text(7.7, 10.45, 'what it sets', ha='center', fontsize=8, fontweight='bold')
    return save(fig, 'ch20_recipe'), None


def ch20_gallery():
    """Four designs drawn from their recipes: crack-like, plant-like, scale-rich, anti-aligned golden."""
    import divisions, qdiv
    from plantdiv import Tissue
    fig, ax = figure(1, 4, 1.95)
    # crack-like: balanced
    segs, _ = div_segments('balanced', 120, seed=3)
    a = ax[0]; schematic(a); draw_square(a, 1.2); walls(a, segs, widths=width_by_birth(len(segs), 1.3, 0.3, 0.45))
    # plant-like: Errera with tension maturation (small run)
    T = Tissue(seed=4, rule='errera', relax=True, t0=0.7, tau=36.0 / (36.0 / math.log(2))).grow(90)
    a = ax[1]; schematic(a)
    eu, ev, el, bt, *_ = T._arrays()
    order = np.argsort(bt); segs2 = []; w2 = []
    nb = max(1, int(bt[bt > -1e8].max()) if np.any(bt > -1e8) else 1)
    ranks = {l: i for i, l in enumerate(sorted({x for x in el if x >= 0}))}
    for u, v, l in zip(eu, ev, el):
        p, q = T.pos[u], T.pos[v]
        segs2.append((p[0], p[1], q[0], q[1]))
        w2.append(1.3 if l < 0 else 0.3 + 1.0 * (ranks[l] + 1) ** -0.45)
    walls(a, segs2, widths=w2)
    # scale-rich
    segs3, _ = div_segments('SR', 220, seed=5)
    a = ax[2]; schematic(a); draw_square(a, 1.2); walls(a, segs3, widths=width_by_birth(len(segs3), 1.3, 0.15, 0.5))
    # anti-aligned golden
    tau = (1 + 5 ** 0.5) / 2
    r = qdiv.run(144, rule=('largest', ('avoid', 1 / tau ** 2, 'low'), 'perp'), seed=0)
    segs4 = [(p[0], p[1], q[0], q[1]) for p, q in zip(r['A'], r['B'])]
    a = ax[3]; schematic(a); draw_square(a, 1.2); walls(a, segs4, widths=width_by_birth(len(segs4), 1.3, 0.3, 0.45))
    labels = [('crack-like', 'area · centroid\n$\\perp$ long axis · split near 1/2'),
              ('plant-like', '$\\propto A^4$ · centroid · shortest\n+ tension maturation'),
              ('scale-rich', 'area · uniform point\nuniform angle · uniform'),
              ('golden quasicrystal', 'largest · fixed $r_0=\\tau^{-2}$\n$\\perp$ long side · anti-aligned')]
    for k, (t, rcp) in enumerate(labels):
        ax[k].set_xlim(-0.03, 1.03); ax[k].set_ylim(-0.03, 1.03)
        ax[k].set_title(t, pad=2, fontsize=7.5)
        ax[k].text(0.5, -0.06, rcp, transform=ax[k].transAxes, ha='center', va='top', fontsize=6, color=INK)
        panel(ax[k], 'ABCD'[k], x=0.0, y=1.0)
    return save(fig, 'ch20_gallery'), None


ALL = ['ch18_twosenses', 'ch18_platestep', 'ch18_lineage', 'ch18_wallmap', 'ch18_cornercut',
       'ch18_forcebalance', 'ch18_angles', 'ch18_sides', 'ch18_linked',
       'ch19_veins', 'ch19_thickness', 'ch19_loops', 'ch19_actin',
       'ch20_recipe', 'ch20_gallery']

if __name__ == '__main__':
    for name in (sys.argv[1:] or ALL):
        print(name, globals()[name](), flush=True)
