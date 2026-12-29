"""python frozen_rc.py q1,q2,.. seconds block [R1,R2,..] : two-parameter version of the geometric problem. Each live cell is blocked at random with probability r (frozen cells always).
For each partition: r_s = smallest r at which blocked cells connect bottom to top (one pass over the walls, all r at once). P(R; r) = fraction of samples with r_s <= r; r = 0 is the original problem.
Below q_c, P at small r goes to a plateau and there is an unstable line r_c(q) where P(R) of different R cross; above q_c P -> 1 for all r. Spanning samples removed."""
import sys, time, numpy as np
from numba import njit
from frozen_geom import leaves, contacts
@njit(cache=True)
def rs(n, I, J, key, o):
    f = np.arange(n+2)
    for k in o:
        a, b = I[k], J[k]
        while f[a] != a: f[a] = f[f[a]]; a = f[a]
        while f[b] != b: f[b] = f[f[b]]; b = f[b]
        f[a] = b; a, b = n, n+1
        while f[a] != a: a = f[a]
        while f[b] != b: b = f[b]
        if a == b: return key[k]
    return 1.
def one(R, q, seed):
    B, C, fr, _ = leaves(float(R), q, seed, 4000000); n = len(B)
    if n == 0: return np.nan
    I, J, W = contacts(B, C)
    if (I == J).any(): return -1.
    lo = np.flatnonzero(C[:, 2] == 1); hi = np.flatnonzero(C[:, 3] == 2); I = np.r_[I, lo, hi]; J = np.r_[J, 0*lo+n, 0*hi+n+1]
    u = np.r_[np.where(fr, 0., np.random.default_rng([seed, 7]).random(n)), 0., 0.]; key = np.maximum(u[I], u[J]); return rs(n, I, J, key, np.argsort(key))
if __name__ == '__main__':
    sec, blk = float(sys.argv[2]), int(sys.argv[3]); qs = sys.argv[1].split(','); Rs = [int(x) for x in sys.argv[4].split(',')] if len(sys.argv) > 4 else [32, 64, 128, 256, 512, 1024]
    for q in qs:
        out = {}
        for R in Rs:
            t = time.time(); X = []; k = 0
            while time.time()-t < sec/len(qs)/len(Rs) and k < 40000: X.append(one(R, float(q), R*10**5+10**9+blk*4*10**4+k)); k += 1
            out[str(R)] = np.array(X)
        np.savez(f'results/rc_{q}_{blk}.npz', **out); print(q, {R: (len(v), int((v < 0).sum()), int(np.isnan(v).sum())) for R, v in out.items()}, flush=True)
