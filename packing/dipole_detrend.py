"""Dx is dominated by x * periodic(log2 x) (poles of A(s) at s = 1 + 2 pi i m/ln2, not cancelled by zeta(s)).
Fit Dx/x = sum_{|m|<=Mmax} c_m e^{2 pi i m log2 x} by least squares, then look for the Riemann zeros in the residual / x^{1/2}."""
import numpy as np, json
d = np.load("results/dipole_series.npz"); x = d["x"].astype(float); Dx = d["Dx"]
lx = np.log(x); keep = x > 1e3; x, lx, Dx = x[keep], lx[keep], Dx[keep]
out = {}
for Mmax in (6, 12):
    cols = [np.ones_like(lx)]
    for m in range(1, Mmax + 1):
        w = 2 * np.pi * m / np.log(2); cols += [np.cos(w * lx), np.sin(w * lx)]
    A = np.array(cols).T
    # weight so that the fit is in units of x^{1/2} residual (equal weight per point in log x)
    coef, *_ = np.linalg.lstsq(A * (x / np.sqrt(x))[:, None], Dx / np.sqrt(x), rcond=None)
    r = (Dx - x * (A @ coef)) / np.sqrt(x)
    q = np.array_split(r, 6); rms = [float(np.sqrt(np.mean(t ** 2))) for t in q]
    win = np.hanning(len(lx)); om = np.arange(5, 45, 0.02)
    P = np.abs(np.array([np.sum((r - r.mean()) * win * np.exp(-1j * o * lx)) for o in om]))
    pk = [i for i in range(1, len(om) - 1) if P[i] > P[i - 1] and P[i] > P[i + 1] and P[i] > 0.12 * P.max()]
    out[Mmax] = dict(periodic_amp_m1=float(np.hypot(coef[1], coef[2])), mean=float(coef[0]), rms_windows=rms,
                     peaks=[round(float(om[i]), 2) for i in pk], heights=[round(float(P[i] / P.max()), 2) for i in pk])
    print(Mmax, "Dx/x mean %.4f, |m=1| %.4f" % (coef[0], out[Mmax]["periodic_amp_m1"]), "residual/x^.5 rms", np.round(rms, 3))
    print("   peaks", out[Mmax]["peaks"]); print("   heights", out[Mmax]["heights"])
json.dump(out, open("results/dipole_detrend.json", "w"), indent=1)
