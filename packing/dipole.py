"""Dipole of the parity-signed square packing (waves/zeta_rule.py rule).
Geometry: in a unit square, shelf k (k>=1) is the strip y in [1-2^{1-k}, 1-2^{-k}) of height 2^-k and holds the
squares n = 2^k..2^{k+1}-1 of side 1/n, left to right: corner offsets a_n = sum_{m=2^k}^{n-1} 1/m, b_n = 1-2^{1-k}.
T_n(x,y) = (a_n + x/n, b_n + y/n). Word w=(n1..nk): side 1/N (N = n1...nk), sign (-1)^k, corner T_w(0).
c(N) = sum over words with product N of sign*corner. Exact recursion: c(N) = -sum_{n|N, n>=2} [a_n mu(N/n) + c(N/n)/n],
so C(s) = sum c(N)N^-s = -A(s)/(zeta(s) zeta(s+1)), A(s) = sum a_n n^-s (same for y with b_n).
Observables, squares of side >= 1/x: M(x) (count), Dx(x), Dy(x) (signed corner sums), M1(x) = sum mu(n)/n (pure d=1 channel).
Predictions: Dx, Dy oscillate at the Riemann gamma_k with envelope x^{1/2} (from 1/zeta(s)); shifted family rho-1 is x^{-1/2},
invisible; the shelf construction adds log-periodic terms at frequencies 2 pi m/ln 2 (from A, B) at envelope x^0."""
import numpy as np, json, sys
X = int(float(sys.argv[1])) if len(sys.argv) > 1 else 10**6
n = np.arange(X + 1, dtype=float)
k = np.zeros(X + 1, dtype=int); k[1:] = np.floor(np.log2(np.arange(1, X + 1)) + 1e-12).astype(int)
inv = np.zeros(X + 1); inv[1:] = 1 / n[1:]
H = np.cumsum(inv)                                   # H[m] = sum_{j<=m} 1/j
a = np.zeros(X + 1); b = np.zeros(X + 1)
idx = np.arange(2, X + 1)
a[idx] = H[idx - 1] - H[2 ** k[idx] - 1]
b[idx] = 1 - 2.0 ** (1 - k[idx])
# Mobius
mu = np.ones(X + 1, dtype=np.int64); pr = np.ones(X + 1, bool); mu[0] = 0
for p in range(2, X + 1):
    if pr[p]:
        pr[2 * p::p] = False; mu[p::p] *= -1
        if p * p <= X: mu[p * p::p * p] = 0
cx = np.zeros(X + 1); cy = np.zeros(X + 1); sg = np.zeros(X + 1); sg[1] = 1
for m in range(1, X // 2 + 1):
    nn = np.arange(2, X // m + 1)
    cx[m * nn] -= a[nn] * sg[m] + cx[m] / nn
    cy[m * nn] -= b[nn] * sg[m] + cy[m] / nn
    sg[m * nn] -= sg[m]
assert np.array_equal(sg.astype(np.int64), mu), "signed word count must be mu"
# brute-force check of the recursion on small N by explicit word enumeration
def words(N, depth=0):
    if N == 1: yield (); return
    for d in range(2, N + 1):
        if N % d == 0:
            for w in words(N // d): yield (d,) + w
for N in (12, 30, 64, 210):
    tx = ty = 0.0
    for w in words(N):
        px = py = 0.0; scale = 1.0
        for d in w: px += scale * a[d]; py += scale * b[d]; scale /= d
        tx += (-1) ** len(w) * px; ty += (-1) ** len(w) * py
    assert abs(tx - cx[N]) < 1e-9 and abs(ty - cy[N]) < 1e-9, (N, tx, cx[N])
print("recursion checked against explicit words (N = 12, 30, 64, 210); signed count = mu up to", X)
M = np.cumsum(mu); Dx = np.cumsum(cx); Dy = np.cumsum(cy); M1 = np.cumsum(mu * inv)
gam = [14.134725, 21.022040, 25.010858, 30.424876, 32.935062, 37.586178, 40.918719, 43.327073]
dy2 = [2 * np.pi * j / np.log(2) for j in range(1, 6)]
lx = np.linspace(np.log(100), np.log(X - 1), 200000); xs = np.exp(lx).astype(int)
win = np.hanning(len(lx)); om = np.arange(5, 45, 0.02)
out = dict(X=X, gamma=gam, dyadic=dy2)
def spec(y):
    return np.abs(np.array([np.sum(y * win * np.exp(-1j * o * lx)) for o in om]))
for name, F, beta in (("M", M, .5), ("Dx", Dx, .5), ("Dy", Dy, .5), ("M1", M1, -.5)):
    y = F[xs] / np.exp(beta * lx)
    # envelope: local rms of F/x^beta in log-windows; drift => wrong beta
    q = np.array_split(y, 8); rms = [float(np.sqrt(np.mean(t ** 2))) for t in q]
    P = spec(y - y.mean()); pk = [i for i in range(1, len(om) - 1) if P[i] > P[i - 1] and P[i] > P[i + 1] and P[i] > 0.12 * P.max()]
    out[name] = dict(beta=beta, rms_windows=rms, peaks=[round(float(om[i]), 2) for i in pk], peak_heights=[round(float(P[i] / P.max()), 2) for i in pk])
    print(f"{name}: F/x^{beta} rms by log-window {np.round(rms, 3)}\n   peaks {out[name]['peaks']}\n   heights {out[name]['peak_heights']}")
print("gamma", np.round(gam, 2)); print("2 pi m/ln2", np.round(dy2, 2))
json.dump(out, open("results/dipole.json", "w"), indent=1)
np.savez("results/dipole_series.npz", x=xs[::20], M=M[xs[::20]], Dx=Dx[xs[::20]], Dy=Dy[xs[::20]], M1=M1[xs[::20]])
