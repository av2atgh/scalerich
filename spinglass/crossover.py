"""python crossover.py : size R_x(q) at which P(R; r=0) = level, for q > q_c; ln R_x = c + b (q-q_c)^(-1/2) (merging fixed points) against a power law ln R_x = c - nu ln(q-q_c)"""
import re, glob, numpy as np
from rc_fit import D as RC
P = {}; g = np.random.default_rng(0)
for f in glob.glob('results/geom_*.txt'):
    for l in open(f):
        if m := re.match(r'q ([\d.]+)', l): q = float(m[1])
        elif m := re.match(r'\s+R\s+(\d+) n\s+(\d+) span ([\d.]+) P_frozen ([\d.]+)', l):
            if int(m[2]) > P.get((q, int(m[1])), (0, 0))[0]: P[q, int(m[1])] = int(m[2]), float(m[4])
for q, d in RC.items():                       # independent seeds: add
    for R, x in d.items(): n, p = P.get((q, R), (0, 0.)); P[q, R] = n+len(x), (n*p+(x == 0).sum())/(n+len(x))
def Rx(q, lev, draw=False):
    Rs = np.array(sorted(R for z, R in P if z == q)); n = np.array([P[q, R][0] for R in Rs]); p = np.array([P[q, R][1] for R in Rs]); p = g.binomial(n, p)/n if draw else p; k = np.flatnonzero((p[:-1] < lev) & (p[1:] >= lev))
    if not len(k): return np.nan
    k = k[0]; L = lambda v: np.log(np.clip(v, 1e-4, 1-1e-4)/(1-np.clip(v, 1e-4, 1-1e-4))); return np.interp(L(lev), L(p[k:k+2]), np.log(Rs[k:k+2]))
if __name__ == '__main__':
    for lev in (.45, .55, .65):
        Q = [q for q in sorted({k[0] for k in P}) if .04 < q < .11 and np.isfinite(Rx(q, lev))]; y = np.array([Rx(q, lev) for q in Q]); b = np.array([[Rx(q, lev, True) for q in Q] for _ in range(300)]); e = np.maximum(np.nanstd(b, 0), .01); Q = np.array(Q)
        print(f'\nP={lev}', ' '.join(f'{q}:{np.exp(v):.0f}({np.exp(v)*s:.0f})' for q, v, s in zip(Q, y, e)))
        for nm, F in (('exp(b/sqrt(q-qc))', lambda a: (Q-a)**-.5), ('power law', lambda a: -np.log(Q-a))):
            def scan(y):          # linear in (c, slope) at each q_c: full scan, no local minima
                best = (np.inf,)
                for a in np.arange(-.1, Q[0]-.0005, .0005): V = np.stack([0*Q+1, F(a)], 1)/e[:, None]; c, *_ = np.linalg.lstsq(V, y/e, rcond=None); best = min(best, (((V@c-y/e)**2).sum(), a, c[1]))
                return best
            s = scan(y); v = np.array([scan(y+e*g.normal(size=len(y))) for _ in range(100)]); V = np.stack([0*Q+1, F(.031)], 1)/e[:, None]; c, *_ = np.linalg.lstsq(V, y/e, rcond=None)
            print(f'  {nm:18s} q_c {s[1]:.4f}({v[:,1].std():.4f}) slope {s[2]:.2f}({v[:,2].std():.2f}) chi2 {s[0]:.1f}/{len(y)-3} | q_c=.031: slope {c[1]:.2f} chi2 {((V@c-y/e)**2).sum():.1f}/{len(y)-2}')
