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


def _content_width(fig):
    """Width (in) of the union of all drawn axes, labels and texts."""
    fig.canvas.draw()
    r = fig.canvas.get_renderer()
    boxes = [a.get_tightbbox(r) for a in fig.axes if a.get_visible()]
    boxes += [t.get_window_extent(r) for t in fig.texts]
    boxes = [b for b in boxes if b is not None and b.width > 0]
    if not boxes:
        return W
    x0 = min(b.x0 for b in boxes); x1 = max(b.x1 for b in boxes)
    return (x1 - x0) / fig.dpi


def _aspect_fill(fig):
    """Smallest ratio (box width / slot width) over the equal-aspect 2D axes."""
    fig.canvas.draw()
    r = 1.0
    for ax in fig.axes:
        if ax.name == '3d' or ax.get_aspect() in ('auto', None):
            continue
        slot = ax.get_position(original=True); box = ax.get_position()
        if slot.width > 0:
            r = min(r, box.width / slot.width)
    return r


def tighten_drawings(fig, margin=0.03):
    """For drawing panels (axis off, 2D), fit the view to what is drawn so it fills the box."""
    import numpy as np
    for ax in fig.axes:
        if ax.name == '3d' or ax.axison or ax.get_aspect() in ('auto', None):
            continue
        dl = ax.dataLim
        if not np.all(np.isfinite([dl.x0, dl.x1, dl.y0, dl.y1])) or dl.width <= 0 or dl.height <= 0:
            continue
        m = margin * max(dl.width, dl.height)
        x0, x1 = ax.get_xlim(); y0, y1 = ax.get_ylim()
        # only shrink the view to the drawing; never widen a view the author set
        ax.set_xlim(max(min(x0, x1), dl.x0 - m), min(max(x0, x1), dl.x1 + m))
        ax.set_ylim(max(min(y0, y1), dl.y0 - m), min(max(y0, y1), dl.y1 + m))


def enlarge_plots(fig, factor=1.25, hmax=6.5):
    """Data figures (no equal-aspect drawing panels) get taller panels, so plots print large."""
    if any(a.name == '3d' or a.get_aspect() not in ('auto', None) for a in fig.axes):
        return
    w, h = fig.get_size_inches()
    fig.set_size_inches(W, min(hmax, h * factor))


def fill_width(fig, target=0.98, hmax=6.5, grow_max=1.5):
    """Grow the height until every equal-aspect panel fills the width of its own slot.
    Stops when the panels fill (ratio >= target), when growth no longer helps, or at hmax."""
    prev = None
    h_start = fig.get_size_inches()[1]
    hmax = min(hmax, grow_max * h_start)
    for _ in range(10):
        ra = _aspect_fill(fig)
        if ra >= target or (prev is not None and ra <= prev + 0.003):
            break
        w, h = fig.get_size_inches()
        nh = min(hmax, h * min(1.6, target / ra + 0.01))
        if nh <= h * 1.002:
            break
        prev = ra
        fig.set_size_inches(W, nh)


def _data_points(ax):
    """Display coordinates of everything drawn in ax (lines densified, markers, scatter)."""
    import numpy as np
    pts = []
    for ln in ax.get_lines():
        if not ln.get_visible():
            continue
        xy = ln.get_xydata()
        if len(xy) == 0:
            continue
        d = ax.transData.transform(xy)
        d = d[np.isfinite(d).all(1)]
        if len(d) > 1:       # densify segments so a line through the box is detected
            seg = np.diff(d, axis=0)
            n = np.clip((np.hypot(*seg.T) / 2).astype(int), 1, 200)
            dense = [d[i] + np.outer(np.linspace(0, 1, n[i], endpoint=False), seg[i]) for i in range(len(seg))]
            d = np.vstack(dense + [d[-1:]])
        pts.append(d)
    for c in ax.collections:
        try:
            off = c.get_offsets()
            if len(off):
                pts.append(c.get_offset_transform().transform(off))
        except Exception:
            pass
    return np.vstack(pts) if pts else np.zeros((0, 2))


def _overlap(leg, pts, r):
    bb = leg.get_window_extent(r).expanded(1.04, 1.08)
    if len(pts) == 0:
        return 0
    return int(((pts[:, 0] > bb.x0) & (pts[:, 0] < bb.x1) & (pts[:, 1] > bb.y0) & (pts[:, 1] < bb.y1)).sum())


def declutter_legends(fig):
    """Move every legend that covers data to the location with the least overlap."""
    locs = ['upper right', 'upper left', 'lower left', 'lower right', 'center right',
            'center left', 'lower center', 'upper center', 'center']
    fig.canvas.draw()
    r = fig.canvas.get_renderer()
    for ax in fig.axes:
        leg = ax.get_legend()
        if leg is None:
            continue
        lb = leg.get_window_extent(r); ab = ax.get_window_extent(r)
        if lb.x0 >= ab.x1 - 1 or lb.x1 <= ab.x0 + 1 or lb.y1 <= ab.y0 + 1 or lb.y0 >= ab.y1 - 1:
            continue          # already outside the axes
        pts = _data_points(ax)
        best = (_overlap(leg, pts, r), None)
        if best[0] == 0:
            continue
        for loc in locs:
            leg.set_loc(loc)
            fig.canvas.draw()
            o = _overlap(leg, pts, r)
            if o < best[0]:
                best = (o, loc)
            if o == 0:
                break
        if best[0] > 0:       # no clear corner: move the legend below the axes, never wider than it
            handles, labels = ax.get_legend_handles_labels()
            n = len(labels)
            leg.remove()
            xb = ax.xaxis.get_tightbbox(r)
            ab = ax.get_window_extent(r)
            drop_pt = ((ab.y0 - xb.y0) if xb is not None else 20.0) * 72.0 / fig.dpi + 3.0
            aw = ab.width
            for ncol in range(min(3, n), 0, -1):
                # anchored to the bottom of the axes, pushed down by the tick labels and the
                # x label in absolute units, so a later change of the axes size cannot overlap
                lg = ax.legend(handles, labels, loc='upper center', bbox_to_anchor=(0.5, 0.0),
                               ncol=ncol, frameon=False, fontsize=6.5,
                               borderaxespad=drop_pt / 6.5, columnspacing=1.0, handlelength=1.6)
                fig.canvas.draw()
                if lg.get_window_extent(r).width <= aw * 1.02 or ncol == 1:
                    break
                lg.remove()
            best = (0, 'below')
        elif best[1] is not None:
            leg.set_loc(best[1])
        print(f'  legend moved in {ax.get_title() or "panel"} -> {best[1]} (overlap {best[0]})')


def _is_panel_letter(t):
    s = t.get_text().strip()
    return len(s) == 1 and s.isupper() and str(t.get_fontweight()) in ('bold', '700')


def align_panels(fig, dx=0.30, dy=0.05):
    """Panel letters as figure-level text, placed from the final panel positions: each letter
    sits dx in left of and dy in above the top-left corner of its axes box; letters in one
    column share x and letters in one row share y. Equal-aspect 2D panels are anchored to the
    left of their slot so that they line up with the panels below them."""
    for ax in fig.axes:
        if ax.name != '3d' and ax.get_aspect() not in ('auto', None):
            ax.set_anchor('W')
    items = []
    for ax in fig.axes:
        for t in list(ax.texts):
            if _is_panel_letter(t):
                items.append([t.get_text(), ax, t.get_fontsize()])
                t.remove()                       # letters must not take part in the layout
    if not items:
        return
    fig.canvas.draw()                            # final layout without the letters
    r = fig.canvas.get_renderer()
    H = fig.get_size_inches()[1]
    for it in items:
        p = it[1].get_position()
        off = dx if it[1].axison else 0.13      # drawings have no y labels to clear
        top = p.y1 * H
        tb = it[1].get_tightbbox(r)              # titles and top tick labels sit above the box
        if tb is not None:
            top = max(top, tb.y1 / fig.dpi - dy + 0.01)
        it += [p.x0 * W - off + dx, top]
    tol = 0.18
    for it in items:
        it.append(min(j[3] for j in items if abs(j[3] - it[3]) < tol))
        it.append(max(j[4] for j in items if abs(j[4] - it[4]) < tol))
    for txt, ax, fs, x0, y1, xc, yr in items:
        fig.text(max(0.01, xc - dx) / W, min(H - 0.14, yr + dy) / H, txt, fontweight='bold',
                 fontsize=fs, ha='left', va='bottom')
    try:
        fig.set_layout_engine('none')            # freeze the layout with the letters placed
    except Exception:
        pass


def save(fig, name, fill=True):
    """Save at exactly the text width; by default grow the height so panels fill the width."""
    if fill:
        tighten_drawings(fig)
        enlarge_plots(fig)
        fill_width(fig)
    declutter_legends(fig)          # may move a legend below its axes ...
    if fill:
        fill_width(fig)             # ... so lay out again before the letters are placed
    align_panels(fig)
    path = os.path.join(FIGS, name + '.pdf')
    fig.savefig(path)
    plt.close(fig)
    return path


def rows(n, ncols=3, h=None, row_h=1.55):
    """n panels in rows of ncols at full width; a short last row is centred.
    Returns (fig, list_of_axes) so callers can index axs[k] or zip over it."""
    nr = -(-n // ncols)
    h = h if h is not None else row_h * nr
    fig = plt.figure(figsize=(W, h), layout='constrained')
    gs = fig.add_gridspec(nr, 2 * ncols)
    axs = []
    for k in range(n):
        r, c = divmod(k, ncols)
        left = n - r * ncols
        off = (ncols - left) if (r == nr - 1 and left < ncols) else 0
        axs.append(fig.add_subplot(gs[r, 2 * c + off:2 * c + off + 2]))
    return fig, axs
