"""Signed resonator bank: resonator n has natural frequency n (units of w0), quality Q, and gain g_n.
Response of one resonator (relative-displacement transmissibility of a base-driven oscillator), u = w/n:
    h(u) = u^2 / (1 - u^2 + i u/Q)       (~u^2 below resonance, -> -1 above)
Bank: H(w) = sum_n g_n h(w/n). Locked: g_n = mu(n) (loop gain z = -1). Detuned: g_n = c_n(z), the coefficients of
1/(1 - z[zeta - 1]) (c_1 = 1, c_N = z sum_{d|N, d>=2} c_{N/d}), i.e. a cascade with gain z per stage.
Prediction (Mellin, strip -2 < Re s < 0 of h):  H(w) ~ - sum_rho' hhat(-rho') w^{rho'} / (z zeta'(rho')),
rho' = roots of zeta(s) = 1 + 1/z (the Riemann zeros at z = -1). hhat(s) = int_0^inf h(u) u^{s-1} du.
Measured as a stepped-sine (steady-state lock-in) sweep on a log-frequency grid; 'time' = ln w."""
import numpy as np, mpmath as mp, json
Q = 5.0; NMAX = 100000
W = np.exp(np.linspace(np.log(20), np.log(2e3), 24000)); L = np.log(W)
def gains(z):
    c = np.zeros(NMAX + 1); c[1] = 1.0
    for m in range(1, NMAX//2 + 1):
        if c[m] != 0: c[2*m::m] += z*c[m]
    return c
def bank(g):
    idx = np.nonzero(g)[0]; gn = g[idx]; H = np.zeros(len(W), complex)
    for a in range(0, len(W), 50):
        u = W[a:a+50, None]/idx[None, :]
        H[a:a+50] = (gn[None, :]*(u**2/(1 - u**2 + 1j*u/Q))).sum(1)
    return H
mp.mp.dps = 20
def hhat(s):   # Mellin of h via u = e^v (checked against a dense trapezoid sum)
    return mp.quad(lambda v: mp.exp(2*v)/(1 - mp.exp(2*v) + 1j*mp.exp(v)/Q)*mp.exp(s*v), mp.linspace(-40, 40, 1601))
def apoints(z, K=6):
    r = [mp.zetazero(k) for k in range(1, K + 1)]
    for zz in np.linspace(-1, z, 11)[1:]:
        r = [mp.findroot(lambda s: 1 - zz*(mp.zeta(s) - 1), x) for x in r]
    return r
out = {}
for z in (-1.0, -0.95, -1.05):
    g = gains(z)
    if z == -1.0:
        mu = np.ones(NMAX + 1, dtype=np.int64); pr = np.ones(NMAX + 1, bool); mu[0] = 0
        for p in range(2, NMAX + 1):
            if pr[p]:
                pr[2*p::p] = False; mu[p::p] *= -1
                if p*p <= NMAX: mu[p*p::p*p] = 0
        assert np.allclose(g, mu), "cascade gains at z=-1 must be mu"
    H = bank(g); R = H/np.sqrt(W)
    rho = apoints(z); gam = np.array([float(r.imag) for r in rho]); bet = np.array([float(r.real) for r in rho])
    # h is causal (analytic for Im u < 0 side), so hhat(-rho) ~ 1e-10: the zero appears through its conjugate rho-bar,
    # coefficient of w^{conj rho} = w^{beta} e^{-i gamma ln w}
    amp = [complex(-hhat(-mp.conj(r))/(z*mp.zeta(mp.conj(r), derivative=1))) for r in rho]
    half = len(L)//2; res = []; fits = []
    for sl in (slice(0, half), slice(half, None)):
        l = L[sl]; cols = []
        for gk in gam: cols += [np.exp(1j*gk*l), np.exp(-1j*gk*l)]
        cols += [np.exp(-0.5*l), np.exp(-1.5*l)]          # smooth remainder terms
        A = np.array(cols).T; c, *_ = np.linalg.lstsq(A, R[sl], rcond=None)
        fits.append((c[1:2*len(gam):2], l.mean()))   # e^{-i gamma l} columns = conjugate zeros
    (c1, l1), (c2, l2) = fits
    for k in range(len(gam)):
        meas_rate = float(np.log(abs(c2[k])/abs(c1[k]))/(l2 - l1))
        pred_c1 = abs(amp[k])*np.exp((bet[k] - 0.5)*l1)
        res.append(dict(gamma=gam[k], re_rho=bet[k], pred_rate=bet[k] - 0.5, meas_rate=meas_rate,
                        pred_amp_win1=pred_c1, meas_amp_win1=float(abs(c1[k])),
                        pred_phase=float(np.angle(amp[k])), meas_phase=float(np.angle(c1[k]))))
    out[str(z)] = res
    print(f"z = {z}:  (gamma, envelope rate pred/meas, amplitude pred/meas in window 1)", flush=True)
    for r in res:
        print(f"   {r['gamma']:7.3f}   {r['pred_rate']:+.3f} / {r['meas_rate']:+.3f}    {r['pred_amp_win1']:.4f} / {r['meas_amp_win1']:.4f}", flush=True)
    np.save(f"results/R_{z}.npy", R)
np.save("results/lnw.npy", L)
json.dump(out, open("results/bank.json", "w"), indent=1)
