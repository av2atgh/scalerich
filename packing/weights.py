"""Predicted vs fitted Riemann amplitudes. D(x) ~ sum_rho 2 Re[R_rho x^rho], R_rho = -Y(rho)/(rho zeta'(rho) zeta(rho+1)),
Y = A (Dx), B (Dy); control M: R = 1/(rho zeta'(rho)). Fit F/sqrt(x) by least squares on cos/sin(gamma_k ln x), k<=K,
plus nuisance terms of the construction (Dx: sqrt(x) * dyadic harmonics; all: x^-1/2 * dyadic harmonics and constant)."""
import numpy as np, mpmath as mp, json
from series import A, B
mp.mp.dps = 20; K = 12
rho = [mp.zetazero(j) for j in range(1, K + 1)]
zp = [mp.zeta(r, derivative=1) for r in rho]
pred = {"M": [1/(r*z) for r, z in zip(rho, zp)],
        "Dy": [-B(r)/(r*z*mp.zeta(r + 1)) for r, z in zip(rho, zp)],
        "Dx": [-A(r)/(r*z*mp.zeta(r + 1)) for r, z in zip(rho, zp)]}
d = np.load("results/dipole_series.npz"); x = d["x"].astype(float); keep = x > 2e3
x = x[keep]; L = np.log(x); gam = np.array([float(r.imag) for r in rho])
om = [2*np.pi*m/np.log(2) for m in range(1, 13)]
out = {}
for name in ("M", "Dy", "Dx"):
    y = d[name][keep] / np.sqrt(x)
    cols = []
    for g in gam: cols += [np.cos(g*L), np.sin(g*L)]
    nz = len(cols)
    cols += [x**-0.5] + [x**-0.5*f(w*L) for w in om[:6] for f in (np.cos, np.sin)]
    if name == "Dx": cols += [np.sqrt(x)] + [np.sqrt(x)*f(w*L) for w in om for f in (np.cos, np.sin)]
    Am = np.array(cols).T; coef, *_ = np.linalg.lstsq(Am, y, rcond=None)
    fit = coef[0:nz:2] - 1j*coef[1:nz:2]          # 2 Re[R x^{i g}] = 2|R|cos(g L + arg R): cos coef = 2 Re R, sin coef = -2 Im R
    fit = fit / 2
    P = np.array([complex(p) for p in pred[name]])
    out[name] = [dict(gamma=round(float(g), 3), pred=[float(abs(p)), float(np.angle(p))], fit=[float(abs(f)), float(np.angle(f))])
                 for g, p, f in zip(gam, P, fit)]
    print(name)
    for g, p, f in zip(gam, P, fit):
        print("  gamma %7.3f  |R| pred %.4f fit %.4f   arg pred %+.3f fit %+.3f" % (g, abs(p), abs(f), np.angle(p), np.angle(f)))
json.dump(out, open("results/weights.json", "w"), indent=1)
