"""Fig. 3 of the note: (a) lock-in of an exponential chirp vs steady state (N = 50); (b) spectrum of the bank
response R = H/sqrt(w) in ln w (N = 1e5, z = -1); (c) envelope of the lowest tone for z = -1, -0.95, -1.05."""
import numpy as np, json, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
plt.rcParams.update({"font.size": 9, "axes.linewidth": 0.6, "pdf.fonttype": 42})
DARK, RED, GREY = "#2b3a55", "#b5523b", "0.45"
gam = [14.1347, 21.0220, 25.0109, 30.4249, 32.9351, 37.5862]
fig, axs = plt.subplots(1, 3, figsize=(7.0, 2.5), gridspec_kw=dict(wspace=0.42))
d = np.load("dsp/results/chirp.npz"); sel = (d["t"] > 30) & (d["t"] < d["t"][-1] - 30)
ax = axs[0]
ax.plot(d["w"][sel], np.abs(d["Hs"][sel]), color=GREY, lw=1.6, label="steady state")
ax.plot(d["w"][sel], np.abs(d["Z"][sel]), color=DARK, lw=0.7, label="lock-in of chirp")
ax.set_xscale("log"); ax.set_xlabel(r"drive frequency $\omega/\omega_0$"); ax.set_ylabel(r"$|H|$"); ax.legend(frameon=False, fontsize=7)
L = np.load("dsp/results/lnw.npy"); R = np.load("dsp/results/R_-1.0.npy")
ax = axs[1]
y = R - R.mean(); win = np.hanning(len(L)); om = np.arange(5, 45, 0.02)
P = np.abs(np.array([np.sum(y*win*np.exp(1j*o*L)) for o in om])); P /= P.max()
for g in gam: ax.axvline(g, color="0.6", ls=":", lw=0.7)
ax.plot(om, P, color=DARK, lw=0.9); ax.set_xlim(5, 45); ax.set_ylim(0, 1.08)
ax.set_xlabel(r"frequency in $\ln\omega$"); ax.set_ylabel("Fourier amplitude (max = 1)")
ax = axs[2]; b = json.load(open("dsp/results/bank.json"))
for z, col, lab in (("-1.0", DARK, r"$z=-1$"), ("-0.95", RED, r"$z=-0.95$"), ("-1.05", GREY, r"$z=-1.05$")):
    Rz = np.load(f"dsp/results/R_{z}.npy"); g1 = b[z][0]["gamma"]
    dem = Rz*np.exp(1j*g1*L); dl = L[1] - L[0]; k = int(2.0/dl); env = np.abs(np.convolve(dem, np.ones(k)/k, mode="valid"))
    lc = np.convolve(L, np.ones(k)/k, mode="valid")
    ax.plot(lc, env, color=col, lw=1.0)
    ax.text(lc[-1] + 0.08, env[-1], lab, color=col, fontsize=7, va="center")
    rate = b[z][0]["pred_rate"]; ax.plot(lc, env[len(env)//2]*np.exp(rate*(lc - lc[len(lc)//2])), color=col, lw=0.5, ls="--")
ax.set_yscale("log"); ax.set_xlabel(r"$\ln\omega$"); ax.set_ylabel(r"envelope of tone $\gamma_1$")
ax.set_xlim(lc[0], lc[-1] + 1.1); ax.minorticks_off(); ax.set_yticks([0.6, 1, 1.5]); ax.set_yticklabels(["0.6", "1", "1.5"])
for ax, t in zip(axs, "abc"): ax.text(-0.27, 1.04, f"({t})", transform=ax.transAxes, fontsize=10, fontweight="bold", va="bottom")
fig.savefig("note/fig3.pdf", bbox_inches="tight"); print("ok")
