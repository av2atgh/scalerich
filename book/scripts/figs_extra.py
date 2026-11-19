"""Extra figures: 3D plate divisions (Ch. 17) and spin-wave mode maps (Ch. 17).

  ch17_snapshot3d : SR and balanced plate divisions of the cube (beyond/d3/div3d.py), drawn in
                    perspective with plates coloured by birth time, and the trace of an SR
                    division on the mid-plane z = 1/2 (a planar section is a 2D tessellation).
  ch17_modes      : energy density of one spin-wave mode on three wire networks at T = 1000
                    (classes/spinwave.py minimal model). For each network, the 60 modes nearest
                    omega0 = 5.5 are computed and the mode with the median participation fraction
                    is drawn; the selection is the statistic of classes/spinwave_avg.py.
Usage: python figs_extra.py [ch17_snapshot3d] [ch17_modes]
"""
import os
import sys

import numpy as np
import matplotlib
from mpl_toolkits.mplot3d.art3d import Poly3DCollection
from matplotlib.collections import LineCollection

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from bookstyle import *  # noqa: E402,F401,F403

sys.path.insert(0, os.path.join(REPO, 'beyond', 'd3'))
sys.path.insert(0, os.path.join(REPO, 'classes'))
sys.path.insert(0, os.path.join(REPO, 'beyond'))
sys.path.insert(0, os.path.join(REPO, 'rg'))


def _cube_edges(ax):
    for a in (0, 1):
        for b in (0, 1):
            for seg in (((a, b, 0), (a, b, 1)), ((a, 0, b), (a, 1, b)), ((0, a, b), (1, a, b))):
                p, q = np.array(seg, float)
                ax.plot(*zip(p, q), color=MUTED, lw=0.5)


def ch17_snapshot3d():
    import div3d
    from matplotlib import cm, colors
    fig = plt.figure(figsize=(W, 1.95), layout='constrained')
    gs = fig.add_gridspec(1, 3)
    cmap = matplotlib.colormaps['viridis']
    for k, (rule, T) in enumerate((('SR', 40), ('balanced', 40))):
        r = div3d.run(T, seed=4, rule=rule)
        ax = fig.add_subplot(gs[0, k], projection='3d')
        polys = [np.asarray(P) for P in r['P']]
        cols = [cmap(t / (T - 1)) for t in range(T)]
        pc = Poly3DCollection(polys, facecolors=cols, edgecolors=INK, linewidths=0.25, alpha=0.55)
        ax.add_collection3d(pc)
        _cube_edges(ax)
        ax.set_xlim(0, 1); ax.set_ylim(0, 1); ax.set_zlim(0, 1)
        ax.set_box_aspect((1, 1, 1)); ax.view_init(elev=22, azim=-58)
        ax.set_axis_off()
        ax.set_title(f'{rule}, $T={T}$ plates', fontsize=8, pad=-2)
        ax.text2D(0.02, 0.95, 'AB'[k], transform=ax.transAxes, fontweight='bold', fontsize=9)
    # section of a larger SR division through z = 1/2
    T = 1500
    r = div3d.run(T, seed=5, rule='SR')
    segs, births = [], []
    for t, P in enumerate(r['P']):
        P = np.asarray(P); z = P[:, 2] - 0.5
        pts = []
        for i in range(len(P)):
            a, b = P[i], P[(i + 1) % len(P)]
            za, zb = z[i], z[(i + 1) % len(P)]
            if za == 0:
                pts.append(a[:2])
            elif za * zb < 0:
                s = za / (za - zb); pts.append((a + s * (b - a))[:2])
        if len(pts) >= 2:
            segs.append((pts[0], pts[1])); births.append(t)
    ax = fig.add_subplot(gs[0, 2])
    births = np.array(births)
    lw = 0.25 + 1.6 * (births + 1.0) ** -0.4
    ax.add_collection(LineCollection(segs, linewidths=lw,
                                     colors=[cmap(np.log1p(b) / np.log1p(T)) for b in births]))
    ax.plot([0, 1, 1, 0, 0], [0, 0, 1, 1, 0], color=INK, lw=0.6)
    ax.set_xlim(0, 1); ax.set_ylim(0, 1); ax.set_aspect('equal'); ax.axis('off')
    ax.set_title(f'section $z=1/2$ of SR, $T={T}$', fontsize=8)
    panel(ax, 'C', x=-0.02, y=1.0)
    sm = cm.ScalarMappable(norm=colors.Normalize(0, 1), cmap=cmap)
    cb = fig.colorbar(sm, ax=fig.axes, shrink=0.6, aspect=25, pad=0.01, location='right')
    cb.set_ticks([0, 1]); cb.set_ticklabels(['first', 'last']); cb.set_label('birth', fontsize=7)
    cb.ax.tick_params(labelsize=6.5)
    print('section segments', len(segs))
    return save(fig, 'ch17_snapshot3d')


def ch17_modes(T=1000, om0=5.5, nev=60):
    import spinwave as sw
    import spinwave_scale as ss
    cases = [('golden-aligned', 'golden, aligned'), ('golden-anti', 'golden, anti-aligned'),
             ('SR', 'SR')]
    fig, axs = figure(1, 3, 2.1)
    out = {}
    for k, (nm, lab) in enumerate(cases):
        X, S = sw.network(ss.build(nm, T, 0), T)
        Ku, Kw, G, info = sw.assemble(X, S)
        om, U, Wv = sw.spectrum_window(Ku, Kw, G, om0, nev)
        pr = sw.density(U, None, om, info, Wv=Wv)
        j = int(np.argsort(pr)[len(pr) // 2])          # median-participation mode
        # element energy density of mode j (same formula as sw.density)
        Eu, Ew, El = info['Eu'], info['Ew'], info['El']
        def val(end):
            return sum(c * U[i, j] for i, c in end)
        u0 = np.array([val(e[0]) for e in Eu]); u1 = np.array([val(e[1]) for e in Eu])
        Jw = np.array(Ew); w0 = Wv[Jw[:, 0], j]; w1 = Wv[Jw[:, 1], j]
        rho = El * (u0 ** 2 + u0 * u1 + u1 ** 2 + w0 ** 2 + w0 * w1 + w1 ** 2) / 3
        rho = rho / El / (rho.sum() / El.sum())             # density relative to the mean
        # element endpoints along each wire
        seg = np.array(info['Eseg'])
        P0 = np.zeros((len(seg), 2)); P1 = np.zeros((len(seg), 2))
        d = X[S[:, 1]] - X[S[:, 0]]
        cnt = np.bincount(seg)
        pos = np.zeros(len(S), int)
        for e, s in enumerate(seg):
            a = pos[s] / cnt[s]; b = (pos[s] + 1) / cnt[s]; pos[s] += 1
            P0[e] = X[S[s, 0]] + a * d[s]; P1[e] = X[S[s, 0]] + b * d[s]
        ax = axs[k]
        L = np.sqrt(T + 1)
        ax.add_collection(LineCollection(np.stack([P0, P1], 1) / L, colors='#c9c9c4', linewidths=0.3,
                                         zorder=1))
        v = np.clip(rho / np.percentile(rho, 99.5), 0, 1)
        keep = v > 0.03                          # draw the mode where it has weight
        o = np.argsort(v[keep])
        seg_on = np.stack([P0[keep], P1[keep]], 1)[o] / L
        ax.add_collection(LineCollection(seg_on, colors=matplotlib.colormaps['inferno_r'](0.25 + 0.75 * v[keep][o]),
                                         linewidths=0.5 + 1.8 * v[keep][o], zorder=2))
        ax.set_xlim(0, 1); ax.set_ylim(0, 1); ax.set_aspect('equal'); ax.axis('off')
        ax.set_title(f'{lab}\n$p={pr[j]:.3f}$, $\\omega={om[j]:.2f}$', fontsize=8)
        panel(ax, 'ABC'[k], x=-0.02, y=1.0)
        out[nm] = dict(p=float(pr[j]), om=float(om[j]), p_med=float(np.median(pr)),
                       p_max=float(pr.max()))
        print(nm, out[nm], flush=True)
    import json
    json.dump(out, open(os.path.join(HERE, 'figs_extra_modes.json'), 'w'), indent=1)
    return save(fig, 'ch17_modes')


if __name__ == '__main__':
    names = sys.argv[1:] or ['ch17_snapshot3d', 'ch17_modes']
    for n in names:
        print(globals()[n]())
