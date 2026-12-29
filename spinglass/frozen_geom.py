"""python frozen_geom.py seconds q1,q2,.. : geometry of the 'frozen<q>' rule at large R (no spins).
P = probability that frozen cells connect bottom to top of the cylinder through shared walls; 1-P = a closed loop of live cells separates them (planar duality, no 4-fold corners).
b = bottleneck: largest l such that cells joined by walls >= l connect bottom to top. b ~ R: long walls lock the system at any T; b bounded: they do not.
Samples with a cell around the cylinder are removed (spanning), their fraction is printed."""
import sys, time, numpy as np
from numba import njit
@njit(cache=True)
def leaves(R, q, seed, nmax):
    np.random.seed(seed); st = np.empty((4000, 4)); tt = np.empty(4000); cs = np.empty((4000, 4), np.int64); B = np.empty((nmax, 4)); C = np.empty((nmax, 4), np.int64); fr = np.empty(nmax, np.bool_)
    st[0] = np.array([0., R, 0., R]); tt[0] = 1.; cs[0] = np.array([0, 0, 1, 2]); m = 1; n = 0; nc = 3
    while m:
        m -= 1; b = st[m].copy(); c = cs[m].copy(); w = b[1]-b[0]; h = b[3]-b[2]; t = tt[m]-np.random.exponential()/(w*h)
        if n+2 >= nmax or m > 3990: return B[:0], C[:0], fr[:0], nc
        if t < 0: B[n] = b; C[n] = c; fr[n] = False; n += 1; continue
        ax = 0 if np.random.random() < w/(w+h) else 2; z = b[ax]+np.random.random()*(b[ax+1]-b[ax])
        for s in (0, 1):
            d = b.copy(); e = c.copy(); d[ax+1-s] = z; e[ax+1-s] = nc
            if np.random.random() < q: B[n] = d; C[n] = e; fr[n] = True; n += 1
            else: st[m] = d; tt[m] = t; cs[m] = e; m += 1
        nc += 1
    return B[:n], C[:n], fr[:n], nc
@njit(cache=True)
def merge(p, cp, lp, hp, q, cq, lq, hq):
    I = np.empty(len(p)+len(q), np.int64); J = I.copy(); W = np.empty(len(I)); i = j = k = 0
    while i < len(p) and j < len(q):
        if cp[i] < cq[j]: i += 1; continue
        if cp[i] > cq[j]: j += 1; continue
        w = min(hp[i], hq[j])-max(lp[i], lq[j])
        if w > 0: I[k] = p[i]; J[k] = q[j]; W[k] = w; k += 1
        if hp[i] < hq[j]: i += 1
        else: j += 1
    return I[:k], J[:k], W[:k]
def contacts(B, C):
    out = []
    for ax, o in ((0, 2), (2, 0)):
        p = np.lexsort((B[:, o], C[:, ax+1])); q = np.lexsort((B[:, o], C[:, ax])); out.append(merge(p, C[p, ax+1], B[p, o], B[p, o+1], q, C[q, ax], B[q, o], B[q, o+1]))
    return [np.concatenate(x) for x in zip(*out)]
@njit(cache=True)
def join(n, I, J, W, ok):
    """adds edges in the given order until nodes n (bottom) and n+1 (top) meet; returns the last W, or 0"""
    f = np.arange(n+2)
    for k in range(len(I)):
        if not (ok[I[k]] and ok[J[k]]): continue
        a, b = I[k], J[k]
        while f[a] != a: f[a] = f[f[a]]; a = f[a]
        while f[b] != b: f[b] = f[f[b]]; b = f[b]
        f[a] = b; a, b = n, n+1
        while f[a] != a: a = f[a]
        while f[b] != b: b = f[b]
        if a == b: return W[k]
    return 0.
def one(R, q, seed):
    B, C, fr, nc = leaves(float(R), q, seed, 3000000)
    if len(B) == 0: return None
    n = len(B); w = B[:, 1]-B[:, 0]; I, J, W = contacts(B, C); lo = np.flatnonzero(C[:, 2] == 1); hi = np.flatnonzero(C[:, 3] == 2)
    span = (I == J).any(); I = np.r_[I, lo, hi]; J = np.r_[J, 0*lo+n, 0*hi+n+1]; W = np.r_[W, w[lo], w[hi]]; o = np.argsort(-W)
    ok = np.r_[fr, True, True]; a = w*(B[:, 3]-B[:, 2])
    return span, join(n, I[o], J[o], W[o], ok), join(n, I[o], J[o], W[o], ok | True), a[~fr].sum()/R**2, n
if __name__ == '__main__':
    sec = float(sys.argv[1]); Rs = [int(r) for r in sys.argv[3].split(',')] if len(sys.argv) > 3 else (16, 32, 64, 128, 256, 512, 1024)
    for q in map(float, sys.argv[2].split(',')):
        print(f'q {q}  (live area ~ R^{-4*q:.2f})')
        for R in Rs:
            t = time.time(); X = []; k = 0; skip = 0
            while time.time()-t < sec/len(Rs) and k < 20000:
                r = one(R, q, R*10**5+k); k += 1
                if r is None: skip += 1
                else: X.append(r)
            if len(X) < 20: print('  R', R, 'too few', len(X), skip); continue
            X = np.array(X, float); s = X[:, 0] > 0; Y = X[~s]; m = len(Y); P = (Y[:, 1] > 0).mean()
            print(f'  R {R:5d} n {m:6d} span {s.mean():.3f} P_frozen {P:.3f}({(P*(1-P)/m)**.5:.3f}) b median {np.median(Y[:,2]):7.2f} quartiles {np.quantile(Y[:,2],.25):7.2f} {np.quantile(Y[:,2],.75):7.2f} | live area {X[:,3].mean():.3f} cells {X[:,4].mean():.0f} skipped {skip}', flush=True)
