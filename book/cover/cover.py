"""Full-wrap paperback cover art (back + spine + front) for Amazon KDP: background pattern only, no text.

Geometry (KDP paperback, no-bleed interior, full-bleed cover):
  trim 6.14 x 9.21 in; bleed 0.125 in on the outer edges;
  spine = pages x 0.002252 in (white paper; cream: 0.0025 in);
  total width  = 0.125 + 6.14 + spine + 6.14 + 0.125
  total height = 0.125 + 9.21 + 0.125
  no text of any kind: title, author, spine and barcode are added by KDP.

The artwork is one SR division (Cowan's rule: cell by area, uniform point, uniform angle)
grown on the whole wrap, so the walls run continuously over back, spine and front. Wall
width falls with birth time (lambda_t = lambda_0 t^-1/2), as in a scale-rich metamaterial.

Usage: python cover.py --pages 258 [--paper color|white|cream] [--seed 11]
Output: cover_art_<pages>p.pdf (full wrap), a PNG preview, and front_art.png (front panel, 300 dpi).
"""
import argparse
import os
import sys

import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection
from matplotlib.patches import Rectangle

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, os.path.join(REPO, 'beyond'))
import divisions  # noqa: E402

TRIM_W, TRIM_H, BLEED = 6.14, 9.21, 0.125
PER_PAGE = {'white': 0.002252, 'cream': 0.0025, 'color': 0.002347}   # color = KDP premium colour

BG = '#0e2240'      # deep ink blue
CELL_DARK = '#0a1a31'
CELL_LIGHT = '#21497f'
WALL = '#efe9dc'    # warm paper white
ACCENT = '#eb6834'  # orange (palette slot 2)
TEXT = '#f7f3ea'




def geometry(pages, paper):
    spine = pages * PER_PAGE[paper]
    W = 2 * BLEED + 2 * TRIM_W + spine
    H = 2 * BLEED + TRIM_H
    x_back = (BLEED, BLEED + TRIM_W)
    x_spine = (BLEED + TRIM_W, BLEED + TRIM_W + spine)
    x_front = (BLEED + TRIM_W + spine, W - BLEED)
    return spine, W, H, x_back, x_spine, x_front


def _mix(c0, c1, f):
    a = np.array(matplotlib.colors.to_rgb(c0)); b = np.array(matplotlib.colors.to_rgb(c1))
    return tuple(a + (b - a) * f)


def artwork(ax, W, H, T, seed, n_accent=3):
    """One SR division over the whole wrap: cells shaded by area (one blue ramp, larger =
    lighter), walls in paper white with width falling with birth time, the first walls in
    the accent colour."""
    r = divisions.run(T, seed=seed, rule='SR', box=(W, H))
    la = np.log(np.asarray(r['leaf_area']))
    f = (la - la.min()) / (la.max() - la.min() + 1e-12)
    for P, fi in zip(r['leaf_polys'], f):
        ax.fill(P[:, 0], P[:, 1], color=_mix(CELL_DARK, CELL_LIGHT, fi ** 1.4), lw=0, zorder=1)
    A, B = r['A'], r['B']
    t = np.arange(1, T + 1)
    width = 0.3 + 5.5 * t ** -0.55
    cols = [ACCENT if i < n_accent else WALL for i in range(T)]
    segs = [((a[0], a[1]), (b[0], b[1])) for a, b in zip(A, B)]
    ax.add_collection(LineCollection(segs, linewidths=width, colors=cols, capstyle='round',
                                     zorder=2))
    return r


def draw(pages, paper='color', seed=11, T=700):
    """Background pattern only (no text): full wrap and the front panel alone."""
    spine, W, H, xb, xs, xf = geometry(pages, paper)
    fig = plt.figure(figsize=(W, H))
    ax = fig.add_axes([0, 0, 1, 1])
    ax.set_xlim(0, W); ax.set_ylim(0, H); ax.axis('off')
    ax.add_patch(Rectangle((0, 0), W, H, color=BG, zorder=0))
    artwork(ax, W, H, T, seed)
    out = os.path.join(HERE, f'cover_art_{pages}p')
    fig.savefig(out + '.pdf', dpi=600)
    fig.savefig(out + '.png', dpi=60)
    fx0 = BLEED + TRIM_W + spine                  # front panel with its bleed, 300 dpi
    ax.set_xlim(fx0, W); fig.set_size_inches(W - fx0, H)
    fig.savefig(os.path.join(HERE, 'front_art.png'), dpi=300)
    plt.close(fig)
    return out + '.pdf', spine, W, H


if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('--pages', type=int, required=True)
    ap.add_argument('--paper', default='color', choices=list(PER_PAGE))
    ap.add_argument('--seed', type=int, default=11)
    ap.add_argument('--T', type=int, default=700)
    a = ap.parse_args()
    path, spine, W, H = draw(a.pages, a.paper, a.seed, a.T)
    print(f'{path}: spine {spine:.3f} in, full cover {W:.3f} x {H:.3f} in (no text)')
