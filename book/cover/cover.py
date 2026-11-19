"""Full-wrap paperback cover (back + spine + front) for Amazon KDP.

Geometry (KDP paperback, no-bleed interior, full-bleed cover):
  trim 6.14 x 9.21 in; bleed 0.125 in on the outer edges;
  spine = pages x 0.002252 in (white paper; cream: 0.0025 in);
  total width  = 0.125 + 6.14 + spine + 6.14 + 0.125
  total height = 0.125 + 9.21 + 0.125
  text kept >= 0.125 in inside the trim and >= 0.0625 in from the spine folds;
  barcode area 2.0 x 1.2 in kept free at the lower right of the back cover.
Spine text needs >= 100 pages (KDP); it reads top to bottom.

The artwork is one SR division (Cowan's rule: cell by area, uniform point, uniform angle)
grown on the whole wrap, so the walls run continuously over back, spine and front. Wall
width falls with birth time (lambda_t = lambda_0 t^-1/2), as in a scale-rich metamaterial.

Usage: python cover.py --pages 320 [--paper white|cream|color] [--seed 11] [--guides] [--plain]
  --plain: artwork only (no title, blurb, spine text or barcode box); also writes front_art.png
Output: book/cover/cover_<pages>p.pdf (and a PNG preview).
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

TITLE = 'Recursive Cell Division'
SUBTITLE = 'A Recipe for Natural and Human Design'
AUTHOR = 'Alexei Vazquez'

BLURB = [
    "Cut a region with a straight wall that runs until it meets another wall. Cut one of the",
    "pieces in the same way, and repeat. Richard Cowan gave this process its mathematical",
    "form as the iterative division of cells. The same recipe underlies crack patterns in",
    "drying films, the walls of dividing plant cells and printed scale-rich metamaterials.",
    "",
    "This book follows the recipe from its mathematics to its uses. Some properties are the",
    "same for every rule: the law of cell areas, four sides per cell on average, and a k$^{-3}$",
    "law in the network of walls. Others follow one choice of the rule. Corner cuts set the",
    "clustering of the network, Pisot split ratios give quasicrystals, aligned cuts make",
    "stiff frameworks, and long spans decide how elastic waves travel. In plant meristems, a",
    "division model built from two measurements predicts the clustering of the wall network",
    "of flower tissue with no free parameter.",
    "",
    "Four parts cover the mathematics of the division, the network it induces, the physics",
    "of frameworks and waves, and plant tissues, leaf veins and the cytoskeleton.",
    "",
    "For researchers and graduate students in statistical physics, network science,",
    "mechanics of materials and developmental biology.",
]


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


def rule_strip(ax, x0, y0, w, h):
    """Six small divisions, one per rule of Table 2.1, with their names."""
    names = ['SR', 'uniform', 'rect', 'centroid', 'balanced', 'regular']
    gap = 0.12
    s = (w - gap * 5) / 6
    for k, name in enumerate(names):
        r = divisions.run(120, seed=3, rule=name, box=(1.0, 1.0))
        xa = x0 + k * (s + gap)
        segs = [((xa + a[0] * s, y0 + a[1] * s), (xa + b[0] * s, y0 + b[1] * s))
                for a, b in zip(r['A'], r['B'])]
        tt = np.arange(1, 121)
        ax.add_patch(Rectangle((xa, y0), s, s, fill=False, ec=WALL, lw=0.6, zorder=6))
        ax.add_collection(LineCollection(segs, linewidths=0.2 + 1.3 * tt ** -0.5, colors=WALL,
                                         zorder=6))
        ax.text(xa + s / 2, y0 - 0.09, name, ha='center', va='top', color=TEXT, fontsize=7.5,
                zorder=6, family='serif', fontname='Times New Roman', style='italic')


def draw(pages, paper='white', seed=11, T=700, guides=False, plain=False):
    spine, W, H, xb, xs, xf = geometry(pages, paper)
    fig = plt.figure(figsize=(W, H))
    ax = fig.add_axes([0, 0, 1, 1])
    ax.set_xlim(0, W)
    ax.set_ylim(0, H)
    ax.axis('off')
    ax.add_patch(Rectangle((0, 0), W, H, color=BG, zorder=0))
    artwork(ax, W, H, T, seed)
    if plain:                     # artwork only: KDP places title, author, spine text and barcode
        out = os.path.join(HERE, f'cover_art_{pages}p')
        fig.savefig(out + '.pdf', dpi=600); fig.savefig(out + '.png', dpi=60)
        # front panel alone (with bleed on three sides), 300 dpi, for KDP Cover Creator
        fx0 = BLEED + TRIM_W + spine
        ax.set_xlim(fx0, W); ax.set_ylim(0, H)
        fig.set_size_inches(W - fx0, H)
        fig.savefig(os.path.join(HERE, 'front_art.png'), dpi=300)
        plt.close(fig)
        return out + '.pdf', spine, W, H

    serif = {'family': 'serif', 'fontname': 'Times New Roman'}

    # Front: title band in the upper third.
    fx0, fx1 = xf
    band_y0, band_y1 = BLEED + 5.75, BLEED + 8.35
    ax.add_patch(Rectangle((fx0 + 0.35, band_y0), fx1 - fx0 - 0.7, band_y1 - band_y0, color=BG,
                           alpha=0.86, zorder=3, lw=0))
    ax.plot([fx0 + 0.55, fx1 - 0.55], [band_y0 + 0.95] * 2, color=ACCENT, lw=1.4, zorder=4)
    cx = (fx0 + fx1) / 2
    ax.text(cx, band_y0 + 2.15, 'Recursive', ha='center', va='center', color=TEXT, fontsize=44,
            zorder=5, **serif)
    ax.text(cx, band_y0 + 1.45, 'Cell Division', ha='center', va='center', color=TEXT,
            fontsize=44, zorder=5, **serif)
    ax.text(cx, band_y0 + 0.55, SUBTITLE, ha='center', va='center', color=TEXT, fontsize=15,
            style='italic', zorder=5, **serif)
    # Front: author at the foot.
    ax.add_patch(Rectangle((fx0 + 1.4, BLEED + 0.5), fx1 - fx0 - 2.8, 0.66, color=BG, alpha=0.86,
                           zorder=3, lw=0))
    ax.text(cx, BLEED + 0.83, AUTHOR.upper(), ha='center', va='center', color=TEXT, fontsize=17,
            zorder=5, **serif)

    # Spine: title and author, reading top to bottom (rotation -90), if >= 100 pages.
    sx0, sx1 = xs
    ax.add_patch(Rectangle((sx0, 0), spine, H, color=BG, alpha=0.8, zorder=3, lw=0))
    if pages >= 100:
        scx = (sx0 + sx1) / 2
        fs = min(15, 72 * (spine - 0.125) * 0.62)
        ax.text(scx, BLEED + TRIM_H - 0.55, TITLE, rotation=-90, ha='center', va='top',
                color=TEXT, fontsize=fs, zorder=5, **serif)
        ax.text(scx, BLEED + 0.55, AUTHOR, rotation=-90, ha='center', va='bottom', color=TEXT,
                fontsize=fs * 0.8, zorder=5, **serif)

    # Back: blurb panel and barcode area.
    bx0, bx1 = xb
    ax.add_patch(Rectangle((bx0 + 0.3, BLEED + 3.35), bx1 - bx0 - 0.6, 5.25, color=BG, alpha=0.88,
                           zorder=3, lw=0))
    y = BLEED + 8.3
    for line in BLURB:
        ax.text(bx0 + 0.55, y, line, ha='left', va='top', color=TEXT, fontsize=10.2, zorder=5,
                **serif)
        y -= 0.215 if line else 0.14
    rule_strip(ax, bx0 + 0.55, BLEED + 3.75, bx1 - bx0 - 1.1, 0.0)
    ax.add_patch(Rectangle((bx1 - 0.25 - 2.0, BLEED + 0.25), 2.0, 1.2, color='white', zorder=6,
                           lw=0))

    if guides:
        for x in (BLEED, xs[0], xs[1], W - BLEED):
            ax.axvline(x, color='magenta', lw=0.4, zorder=9)
        for yv in (BLEED, H - BLEED):
            ax.axhline(yv, color='magenta', lw=0.4, zorder=9)

    out = os.path.join(HERE, f'cover_{pages}p' + ('_guides' if guides else ''))
    fig.savefig(out + '.pdf', dpi=600)
    fig.savefig(out + '.png', dpi=60)
    plt.close(fig)
    return out + '.pdf', spine, W, H


if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('--pages', type=int, required=True)
    ap.add_argument('--paper', default='white', choices=list(PER_PAGE))
    ap.add_argument('--seed', type=int, default=11)
    ap.add_argument('--T', type=int, default=700)
    ap.add_argument('--guides', action='store_true')
    ap.add_argument('--plain', action='store_true', help='artwork only, no text')
    a = ap.parse_args()
    path, spine, W, H = draw(a.pages, a.paper, a.seed, a.T, a.guides, a.plain)
    print(f'{path}: spine {spine:.3f} in, full cover {W:.3f} x {H:.3f} in')
