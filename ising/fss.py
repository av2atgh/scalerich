"""Finite-size scaling engine. Weight exp(x * sum_b g_b s_i s_j) on any ferromagnetic graph.
Per sample: 0 m2c 1 m4c (cluster estimators) 2 F(k_min) cluster 3 S/n 4 (S/n)^2 5 m2 6 m2*S/n 7 m4 8 m4*S/n 9 F 10 F*S/n."""
import numpy as np, numba as nb
from model import partition, contacts, bonds, m1sq, TC0, _find

@nb.njit(cache=True, fastmath=True)
def mc(n, I, J, g, x, w, cs, s, nth, nms, seed):
    np.random.seed(seed)
    P = 1-np.exp(-2*x*g); par = np.empty(n, np.int32); Q = np.zeros((n, 5)); flip = np.empty(n, np.int8); out = np.zeros(11)
    for t in range(nth+nms):
        for i in range(n): par[i] = i; flip[i] = 1 if np.random.random() < .5 else -1
        for b in range(len(I)):
            i = I[b]; j = J[b]
            if s[i] == s[j] and np.random.random() < P[b]:
                ri = _find(par, i); rj = _find(par, j)
                if ri < rj: par[rj] = ri
                elif rj < ri: par[ri] = rj
        if t < nth:
            for i in range(n): s[i] = flip[_find(par, i)]
            continue
        Q[:] = 0.
        for i in range(n):
            r = _find(par, i); s[i] = flip[r]; Q[r, 0] += w[i]
            for a in range(4): Q[r, a+1] += w[i]*cs[i, a]
        s2 = 0.; s4 = 0.; f = 0.; m = 0.; a1 = 0.; a2 = 0.; a3 = 0.; a4 = 0.
        for r in range(n):
            q = Q[r, 0]
            if q > 0:
                s2 += q*q; s4 += q**4; e = flip[r]; m += e*q
                f += Q[r,1]**2+Q[r,2]**2+Q[r,3]**2+Q[r,4]**2
                a1 += e*Q[r,1]; a2 += e*Q[r,2]; a3 += e*Q[r,3]; a4 += e*Q[r,4]
        S = 0.
        for b in range(len(I)): S += g[b]*s[I[b]]*s[J[b]]
        S /= n; F = (a1*a1+a2*a2+a3*a3+a4*a4)/2; m2 = m*m
        v = (s2, 3*s2*s2-2*s4, f/2, S, S*S, m2, m2*S, m2*m2, m2*m2*S, F, F*S)
        for k in range(11): out[k] += v[k]
    return out/nms

def phases(x, y):
    return np.stack([np.cos(2*np.pi*x), np.sin(2*np.pi*x), np.cos(2*np.pi*y), np.sin(2*np.pi*y)], 1)

def superspin(R, kind, seed, l=16):
    """R^2 superspins. kind: 'side'|'sr'|'cell' contact graph, 'pure' square lattice, 'rbim' iid couplings on it
    (gamma-distributed, mean 1, coefficient of variation .7)."""
    n = R*R
    if kind in ('pure', 'rbim'):
        idx = np.arange(n).reshape(R, R); X, Y = np.divmod(np.arange(n), R)
        I = np.r_[idx.ravel(), idx.ravel()]; J = np.r_[np.roll(idx, -1, 0).ravel(), np.roll(idx, -1, 1).ravel()]
        g = np.ones(2*n) if kind == 'pure' else np.random.default_rng(seed).gamma(1/.49, .49, 2*n)
        return n, I.astype(np.int32), J.astype(np.int32), g, np.full(n, 1/n), phases(X/R, Y/R)
    L = R*l; lab = partition(L, n, kind, seed, wmin=1); I, J, c = contacts(lab)
    a = np.bincount(lab.ravel()); q = lab.ravel(); X, Y = np.divmod(np.arange(L*L), L)
    cx = np.bincount(q, X)/a; cy = np.bincount(q, Y)/a          # boxes never wrap
    return n, I, J, c/l, a/(L*L), phases((cx+.5)/L, (cy+.5)/L)

def full(R, l, p, kind, seed):
    """full spin model: R^2 domains of mean size l, L = R*l, x = J/T"""
    L = R*l; lab = partition(L, R*R, kind, seed, wmin=2 if l > 4 else 1); I, J, W = bonds(lab); X, Y = np.divmod(np.arange(L*L), L)
    return L*L, I, J, np.where(W, p, 1.), np.full(L*L, 1/(L*L)), phases(X/L, Y/L)

def observables(A, R):
    """A: samples x 11 -> U, xi/R, m2, dU/dx, d(xi/R)/dx, dln m2/dx, var S per site (n = sites passed separately)"""
    a = A.mean(0); cov = lambda k: (A[:, k+1]-A[:, k]*A[:, 3]).mean()   # times n outside
    k = 2*np.sin(np.pi/R); X = lambda m2, F: np.sqrt(max(m2/F-1, 1e-12))/(k*R)
    U = 1-a[1]/3/a[0]**2; xi = X(a[0], a[2]); d2 = cov(5); d4 = cov(7); dF = cov(9)
    dU = -(d4/a[0]**2-2*a[1]*d2/a[0]**3)/3
    dxi = (d2/a[2]-a[0]*dF/a[2]**2)/(2*xi*(k*R)**2)
    return np.array([U, xi, a[0], dU, dxi, d2/a[0], (A[:, 4]-A[:, 3]**2).mean()])
