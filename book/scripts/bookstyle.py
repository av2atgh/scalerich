"""Shared figure style for the book (6.14 x 9.21 in monograph, text width 4.615 in).

Every book figure is drawn at its printed size, so fonts print at the sizes set here.
Rules (from the dataviz method, adapted to print):
- full text width: W = 4.6 in; heights in proportion to content;
- Times-like text and STIX math, 8 pt labels, 7 pt ticks, 9 pt bold panel letters A, B, C;
- one y-scale per axes (never twin axes);
- categorical colours in fixed order, each series also carries a marker and a line style,
  so the figure reads in greyscale; direct labels for <= 4 series;
- thin lines (0.9-1.2 pt), recessive axes (0.6 pt spines, no top/right spines);
- schematic walls: black, line width decreasing with birth time.
Use: from bookstyle import *; fig, axs = figure(rows, cols, h); ...; save(fig, 'name').
"""
import os
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
FIGS = os.path.join(os.path.dirname(HERE), 'figs')
REPO = os.path.dirname(os.path.dirname(HERE))       # ~/av2atg/scalerich

W = 4.6          # full text width, inches
WH = 2.25        # half width (two side-by-side panels)

# Categorical order (validated: dataviz reference palette, light mode, slots 1-6).
C = ['#2a78d6', '#eb6834', '#1baf7a', '#eda100', '#e87ba4', '#008300']
MARK = ['o', 's', '^', 'D', 'v', 'P']
LS = ['-', '--', '-.', ':', (0, (5, 1.5, 1, 1.5)), (0, (1, 1))]
INK = '#222222'      # text and walls
MUTED = '#777777'    # reference lines, guides
LIGHT = '#d9d9d6'    # fills, shading
GRID = '#e6e6e3'

# Fixed identity of the six rules of Table 2.1 (colour, marker) used in every figure.
RULE = {
    'SR':       (C[0], 'o'),
    'uniform':  (C[1], 's'),
    'rect':     (C[2], '^'),
    'centroid': (C[3], 'D'),
    'balanced': (C[4], 'v'),
    'regular':  (C[5], 'P'),
}

plt.rcParams.update({
    'font.family': 'serif',
    'font.serif': ['Times New Roman', 'Times', 'DejaVu Serif'],
    'mathtext.fontset': 'stix',
    'font.size': 8, 'axes.labelsize': 8, 'axes.titlesize': 8,
    'xtick.labelsize': 7, 'ytick.labelsize': 7, 'legend.fontsize': 7,
    'axes.linewidth': 0.6, 'xtick.major.width': 0.6, 'ytick.major.width': 0.6,
    'xtick.minor.width': 0.4, 'ytick.minor.width': 0.4,
    'xtick.major.size': 3, 'ytick.major.size': 3, 'xtick.minor.size': 1.6, 'ytick.minor.size': 1.6,
    'axes.spines.top': False, 'axes.spines.right': False,
    'axes.edgecolor': INK, 'axes.labelcolor': INK, 'xtick.color': INK, 'ytick.color': INK,
    'text.color': INK, 'lines.linewidth': 1.1, 'lines.markersize': 3.5,
    'legend.frameon': False, 'legend.handlelength': 1.8,
    'savefig.dpi': 600, 'savefig.bbox': 'standard', 'savefig.pad_inches': 0.02,
    'pdf.fonttype': 42,
})


def figure(rows=1, cols=1, h=None, **kw):
    """Full-width figure, exactly W wide (constrained layout, no tight bbox); h in inches."""
    h = h if h is not None else 1.9 * rows
    kw.setdefault('layout', 'constrained')
    fig, axs = plt.subplots(rows, cols, figsize=(W, h), **kw)
    return fig, axs


def panel(ax, s, x=-0.16, y=1.04):
    ax.text(x, y, s, transform=ax.transAxes, fontweight='bold', fontsize=9, va='bottom')


def schematic(ax):
    """Axes for a drawing: equal aspect, no frame."""
    ax.set_aspect('equal')
    ax.axis('off')


def walls(ax, segs, widths=None, color=INK, w0=1.6, w1=0.35, z=2):
    """Draw wall segments [(x0,y0,x1,y1), ...] in birth order; width falls with birth rank."""
    from matplotlib.collections import LineCollection
    n = len(segs)
    if widths is None:
        widths = [w1 + (w0 - w1) * (1 - i / max(n - 1, 1)) ** 2 for i in range(n)]
    lc = LineCollection([((a, b), (c, d)) for a, b, c, d in segs], linewidths=widths,
                        colors=color, capstyle='round', zorder=z)
    ax.add_collection(lc)
    return lc


def save(fig, name):
    path = os.path.join(FIGS, name + '.pdf')
    fig.savefig(path)
    plt.close(fig)
    return path
