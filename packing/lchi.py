"""chi_4-signed packing: weight of a square = (-1)^depth * prod chi4(n_i) over its address (even n carry weight 0).
Generating series 1/(1 + [L(s,chi4) - 1]) = 1/L(s,chi4): signed count M_chi(x) = sum_{n<=x} mu(n) chi4(n).
Vertical dipole: C_y = -B_chi(s)/(L(s,chi) L(s+1,chi)), B_chi = sum chi(n) b_n n^-s. Predicted residues vs fit."""
import numpy as np, mpmath as mp, json
mp.mp.dps = 20
X = 10**6
chi = np.zeros(X + 1); chi[1::4] = 1; chi[3::4] = -1
k = np.zeros(X + 1, dtype=int); k[1:] = np.floor(np.log2(np.arange(1, X + 1)) + 1e-12).astype(int)
b = np.zeros(X + 1); b[2:] = 1 - 2.0**(1 - k[2:])
sg = np.zeros(X + 1); sg[1] = 1; cy = np.zeros(X + 1)
for m in range(1, X//2 + 1):
    if sg[m] == 0 and cy[m] == 0: continue
    nn = np.arange(2, X//m + 1); w = chi[nn]
    cy[m*nn] -= w*(b[nn]*sg[m] + cy[m]/nn); sg[m*nn] -= w*sg[m]
mu = np.ones(X + 1, dtype=np.int64); pr = np.ones(X + 1, bool); mu[0] = 0
for p in range(2, X + 1):
    if pr[p]:
        pr[2*p::p] = False; mu[p::p] *= -1
        if p*p <= X: mu[p*p::p*p] = 0
assert np.allclose(sg, mu*chi), "signed chi-weighted count must be mu*chi4"
print("signed chi4 count = mu(n) chi4(n) for all n <=", X)
chiL = [0, 1, 0, -1]
L = lambda s: mp.dirichlet(s, chiL)
# zeros of L(s,chi4) on the critical line: refine sign changes of the real function e^{i theta} L
guess = [6.02, 10.24, 12.99, 16.34, 18.29, 21.45, 23.28, 25.73, 28.36, 29.66]
rho = [mp.findroot(lambda t: L(mp.mpf(1)/2 + 1j*t), g) for g in guess]
rho = [mp.mpf(1)/2 + 1j*mp.re(t) for t in rho]
gam = np.array([float(r.imag) for r in rho]); print("zeros of L(s,chi4):", np.round(gam, 4))
def S(s, kk):   # sum_{n in shelf kk} chi(n) n^-s
    if kk == 1: return -mp.power(3, -s)
    a0, a1 = mp.mpf(2)**(kk - 2), mp.mpf(2)**(kk - 1)
    return mp.power(4, -s)*(Zh(s, a0 + 0.25) - Zh(s, a1 + 0.25) - Zh(s, a0 + 0.75) + Zh(s, a1 + 0.75))
from series import Rasym
def Zh(s, a):
    if a < 2**10: return mp.zeta(s, a)
    return mp.power(a, 1 - s)/(s - 1) + mp.power(a, -s)/2 + Rasym(s, a)
def Bchi(s): return L(s) - 1 - 2*mp.fsum(mp.power(2, -kk)*S(s, kk) for kk in range(1, 70))
Lp = [mp.diff(L, r) for r in rho]
pred = {"M": [1/(r*l) for r, l in zip(rho, Lp)], "Dy": [-Bchi(r)/(r*l*L(r + 1)) for r, l in zip(rho, Lp)]}
Mx = np.cumsum(sg); Dy = np.cumsum(cy)
lx = np.linspace(np.log(2e3), np.log(X - 1), 60000); xs = np.exp(lx).astype(int)
out = dict(zeros=gam.tolist())
riem = [14.1347, 21.0220, 25.0109]
for name, F in (("M", Mx), ("Dy", Dy)):
    y = F[xs]/np.sqrt(xs)
    cols = []
    for g in gam: cols += [np.cos(g*lx), np.sin(g*lx)]
    nz = len(cols); cols += [xs**-0.5] + [xs**-0.5*f(2*np.pi*m/np.log(2)*lx) for m in range(1, 7) for f in (np.cos, np.sin)]
    Am = np.array(cols).T; c, *_ = np.linalg.lstsq(Am, y, rcond=None); fit = (c[0:nz:2] - 1j*c[1:nz:2])/2
    win = np.hanning(len(lx)); om = np.arange(3, 32, 0.02)
    P = np.abs(np.array([np.sum((y - y.mean())*win*np.exp(-1j*o*lx)) for o in om])); P /= P.max()
    pk = [round(float(om[i]), 2) for i in range(1, len(om)-1) if P[i] > P[i-1] and P[i] > P[i+1] and P[i] > 0.12]
    Pr = np.array([complex(p) for p in pred[name]])
    rel = np.abs(np.abs(fit[:8])/np.abs(Pr[:8]) - 1); dph = np.abs(np.angle(fit[:8]/Pr[:8]))
    out[name] = dict(peaks=pk, pred=[[abs(p), float(np.angle(p))] for p in Pr], fit=[[abs(f), float(np.angle(f))] for f in fit],
                     median_rel=float(np.median(rel)), max_rel=float(rel.max()), max_dphase=float(dph.max()),
                     power_at_riemann=[float(np.interp(g, om, P)) for g in riem])
    print(f"{name}: peaks {pk}\n   first 8 zeros: |R| median dev {np.median(rel):.3f}, max {rel.max():.3f}, max dphase {dph.max():.3f}"
          f"\n   spectrum at Riemann gamma_1..3: {np.round(out[name]['power_at_riemann'], 3)}")
json.dump(out, open("results/lchi.json", "w"), indent=1)
