"""Figures of the packing note. Run from packing/: python3 note/figs.py -> note/fig1.pdf, note/fig2.pdf"""
import numpy as np, json, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
plt.rcParams.update({"font.size": 9, "axes.linewidth": 0.6, "pdf.fonttype": 42})
DARK, LIGHT = "#2b3a55", "#d9dee8"
def offsets(n):
    k = int(np.floor(np.log2(n))); a = sum(1/m for m in range(2**k, n)); return a, 1 - 2.0**(1 - k)
def draw(ax, x0, y0, l, depth, lmin):
    ax.add_patch(Rectangle((x0, y0), l, l, fc=DARK if depth % 2 == 0 else LIGHT, ec="none"))
    n = 2
    while l/n >= lmin:
        a, b = offsets(n); draw(ax, x0 + l*a, y0 + l*b, l/n, depth + 1, lmin); n += 1
gam = [14.1347, 21.0220, 25.0109, 30.4249, 32.9351, 37.5862, 40.9187, 43.3271, 48.0052, 49.7738, 52.9703, 56.4462]
def spectrum(L, y):
    win = np.hanning(len(L)); om = np.arange(5, 45, 0.02)
    P = np.abs(np.array([np.sum((y - y.mean())*win*np.exp(-1j*o*L)) for o in om])); return om, P/P.max()
d = np.load("results/dipole_series.npz"); x = d["x"].astype(float); keep = x > 2e3; x = x[keep]; L = np.log(x)
yDy = d["Dy"][keep]/np.sqrt(x)
om2 = [2*np.pi*m/np.log(2) for m in range(1, 13)]
cols = [np.sqrt(x)] + [np.sqrt(x)*f(w*L) for w in om2 for f in (np.cos, np.sin)]
Am = np.array(cols).T; c, *_ = np.linalg.lstsq(Am, d["Dx"][keep]/np.sqrt(x), rcond=None)
yDx_raw = d["Dx"][keep]/np.sqrt(x); yDx = yDx_raw - Am @ c
# ---------- Fig 1
fig, axs = plt.subplots(1, 3, figsize=(7.0, 2.5), gridspec_kw=dict(width_ratios=[1.25, 1.3, 1.3], wspace=0.30))
ax = axs[0]; draw(ax, 0, 0, 1, 0, 1/60); ax.set_xlim(0, 1); ax.set_ylim(0, 1); ax.set_aspect(1); ax.axis("off")
ax.add_patch(Rectangle((0, 0), 1, 1, fc="none", ec="k", lw=0.6))
for ax, y, lab in ((axs[1], yDy, r"$D_y(x)/\sqrt{x}$"), (axs[2], yDx, r"$[D_x(x)-x\,\Pi(\log_2 x)]/\sqrt{x}$")):
    om, P = spectrum(L, y)
    for g in gam[:8]: ax.axvline(g, color="0.6", ls=":", lw=0.7)
    ax.plot(om, P, color=DARK, lw=0.9); ax.set_xlim(5, 45); ax.set_ylim(0, 1.08)
    ax.set_xlabel(r"frequency in $\ln x$"); ax.set_title(lab, fontsize=9)
axs[1].set_ylabel("Fourier amplitude (max = 1)")
om, P = spectrum(L, yDx_raw); axs[2].plot(om, P, color="#b5523b", lw=0.7, alpha=0.8)
for w in om2[:4]: axs[2].axvline(w, color="#b5523b", ls="--", lw=0.5)
axs[2].text(11.0, 0.97, "before removal", color="#b5523b", fontsize=7, va="top")
for ax, t in zip(axs, "abc"): ax.text(-0.02 if t == "a" else -0.16, 1.04, f"({t})", transform=ax.transAxes, fontsize=10, fontweight="bold", va="bottom")
fig.savefig("note/fig1.pdf", bbox_inches="tight")
# ---------- Fig 2
w = json.load(open("results/weights.json")); mo = np.load("results/moments_series.npz")
fig, axs = plt.subplots(1, 3, figsize=(7.0, 2.5), gridspec_kw=dict(wspace=0.48))
ax = axs[0]
for name, mk, col in (("M", "o", "0.35"), ("Dy", "s", DARK), ("Dx", "^", "#b5523b")):
    p = [e["pred"][0] for e in w[name][:10]]; f = [e["fit"][0] for e in w[name][:10]]
    ax.loglog(p, f, mk, ms=3.5, mfc="none", color=col, label={"M": r"$M$", "Dy": r"$D_y$", "Dx": r"$D_x$"}[name])
lim = [1e-3, 0.12]; ax.plot(lim, lim, "k-", lw=0.5); ax.set_xlim(lim); ax.set_ylim(lim)
ax.set_xlabel(r"predicted $|R_\rho|$"); ax.set_ylabel(r"fitted $|R_\rho|$"); ax.legend(frameon=False, fontsize=7, loc="upper left")
xm = mo["x"].astype(float); Lm = np.log(xm)
ax = axs[1]
for g in gam[:8]: ax.axvline(g, color="0.6", ls=":", lw=0.7)
for key, col, lab in (("area", "0.45", "area $P_0$"), ("Py", DARK, "$P_y$")):
    om, P = spectrum(Lm, mo[key]*xm**1.5); ax.plot(om, P, color=col, lw=0.9, label=lab)
ax.set_xlim(5, 45); ax.set_ylim(0, 1.25); ax.set_xlabel(r"frequency in $\ln x$"); ax.set_ylabel("Fourier amplitude of tail $x^{3/2}$")
ax.legend(frameon=False, fontsize=7, loc="upper right", ncol=2)
ax = axs[2]
ax.plot(Lm, mo["Px"]*xm, color="#b5523b", lw=0.6)
ax.set_xlabel(r"$\ln x$"); ax.set_ylabel(r"$[P_x(\infty)-P_x(x)]\,x$", labelpad=1)
for ax, t in zip(axs, "abc"): ax.text(-0.25, 1.04, f"({t})", transform=ax.transAxes, fontsize=10, fontweight="bold", va="bottom")
fig.savefig("note/fig2.pdf", bbox_inches="tight")
print("ok")
