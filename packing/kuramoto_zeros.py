"""The zeros as an uncoupled Kuramoto ensemble (K = 0): natural frequencies gamma_k, weights a_k = 1/|rho zeta'(rho)|,
phases phi_k = arg(1/(rho zeta'(rho))). M(x)/sqrt(x) ~ 2 Re sum a_k e^{i(gamma_k t + phi_k)}, t = ln x.
Weighted order parameter r(t) = |sum a_k e^{i(gamma_k t + phi_k)}| / sum a_k. With linearly independent gamma_k
(Kronecker) r comes arbitrarily close to 1 at some t: transient coherence, hence M/sqrt(x) unbounded (Ingham 1942)."""
import numpy as np, mpmath as mp, json
mp.mp.dps = 15; K = 60
rho = [mp.zetazero(k) for k in range(1, K + 1)]
c = np.array([complex(1/(r*mp.zeta(r, derivative=1))) for r in rho]); g = np.array([float(r.imag) for r in rho])
a = np.abs(c); ph = np.angle(c)
out = {}
for T in (1e3, 1e4, 1e5):
    best = 0.0; tb = 0.0
    for t0 in np.arange(0, T, 1e3):
        t = t0 + np.linspace(0, 1e3, 200001)[:-1]
        t = t[t > 20]            # exclude the trivial alignment near t = 0 (x = 1)
        if t.size == 0: continue
        r = np.abs(np.exp(1j*(np.outer(t, g) + ph)) @ a)/a.sum()
        i = r.argmax()
        if r[i] > best: best, tb = float(r[i]), float(t[i])
    out[str(int(T))] = dict(max_r=best, t=tb); print(f"t <= {T:.0e}: max r = {best:.3f} at t = {tb:.1f}")
print("time-averaged r^2 (incoherent value sum a^2/(sum a)^2):", float((a**2).sum()/a.sum()**2))
json.dump(out, open("results/kuramoto_zeros.json", "w"), indent=1)
