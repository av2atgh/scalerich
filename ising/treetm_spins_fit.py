import numpy as np
from treetm_fit import load, est
g = np.random.default_rng(0); rs = lambda D: D[g.integers(0, len(D), len(D))]
def X(A, B, f):
    d = np.polyfit(T-1.55, f(B)-f(A), 3); r = np.roots(d); r = r[abs(r.imag) < 1e-9].real; return 1.55+r[np.argmin(abs(r))]
for nm, f in est.items():
    for R in (8, 16):
        k, A = load('spins', R); _, B = load('spins', 2*R); T = 1/k; print(f'spins l=8 {nm} {R}-{2*R} ({len(A)},{len(B)}): T2 {X(A,B,f):.4f}({np.std([X(rs(A),rs(B),f) for _ in range(200)]):.4f})')
