"""python flow.py : flow of the connection probability P(q, R), x = ln R, from all geom_*.txt.
Model: one-parameter flow dP/dx = (1-P) g(P, q), g = q a - b P + c P^2 (+ optional q P term); P = 1 is a fixed point; for q < q_c two more fixed points, P_inf stable, which merge at q_c (saddle-node):
q_c = b^2/(4ac), P* = b/2c; below q_c P_inf = P* - sqrt((q_c-q) a/c); above, ln R_x = pi/sqrt(...) = essential singularity.
P(x0) of each q is free. Compared with a threshold-free model (c = 0: P -> plateau < 1 for q a < b, else 1; continuous)."""
import re, glob, sys, numpy as np
from scipy.optimize import least_squares
D = {}
for f in glob.glob('results/geom_*.txt'):
    for l in open(f):
        if m := re.match(r'q ([\d.]+)', l): q = float(m[1])
        elif m := re.match(r'\s+R\s+(\d+) n\s+(\d+) span ([\d.]+) P_frozen ([\d.]+)', l): D.setdefault((q, int(m[1])), []).append((int(m[2]), float(m[4])))
# same seeds are used in different runs of one (q, R): keep the longest run only
D = {k: max(v) for k, v in sorted(D.items())}
if __name__ == '__main__':
    qs = sorted({k[0] for k in D}); [print(f'q {q:.3f} '+' '.join(f'{R}:{D[q, R][1]:.3f}({(D[q, R][1]*(1-D[q, R][1])/D[q, R][0])**.5:.3f})' for _, R in sorted(k for k in D if k[0] == q))) for q in qs]
    def run(p, use, kind, ret=False):
        a, b, c, e = p[:4]; c = 0 if kind == 'c=0' else c; e = 0 if kind != 'qP' else e; r = []; out = {}
        for i, q in enumerate(use):
            Rs = sorted(R for (z, R) in D if z == q and R >= lo); P = 1/(1+np.exp(-p[4+i])); x = np.log(Rs[0])
            for R in Rs:
                n = max(1, int(np.ceil((np.log(R)-x)/.05))); h = (np.log(R)-x)/n; F = lambda P: (1-P)*(q*a-b*P+c*P*P+e*q*P)
                for _ in range(n): k1 = F(P); k2 = F(P+h*k1/2); P = min(max(P+h*k2, 1e-6), 1.)
                x = np.log(R); N, o = D[q, R]; s = (P*(1-P)/N+.25/N**2)**.5; r.append((o-P)/max(s, .5/N)); out[q, R] = P
        return out if ret else np.array(r)
    for lo in (16, 32, 64):
        for hi in (.07, .13):
            use = [q for q in qs if q < hi and sum(1 for z, R in D if z == q and R >= lo) > 2]
            for kind in ('c=0', 'saddle', 'qP'):
                best = min((least_squares(run, [a, b, 2*b, 0]+[np.log(o/(1-o)) for q in use for o in [min(max(D[q, min(R for z, R in D if z == q and R >= lo)][1], .01), .98)]], args=(use, kind), bounds=([0, 0, 0, -50]+[-9]*len(use), [90, 90, 90, 50]+[9]*len(use))) for a, b in ((5, 1.5), (8, 3.), (3, .7))), key=lambda s: s.cost)
                a, b, c, e = best.x[:4]; k = {'c=0': 2, 'saddle': 3, 'qP': 4}[kind]; d = len(best.fun)-k-len(use); msg = ''
                if kind != 'c=0':
                    ql = np.linspace(.001, .3, 30000); B = b-(e if kind == 'qP' else 0)*ql; disc = B*B-4*c*a*ql; z = np.flatnonzero(disc < 0); qc = ql[z[0]] if len(z) else np.nan; Ps = (B[z[0]]/(2*c) if len(z) else np.nan); J = best.jac; cov = np.linalg.pinv(J.T@J); g = np.zeros(len(best.x))
                    if kind == 'saddle': g[:3] = -b*b/(4*a*a*c), b/(2*a*c), -b*b/(4*a*c*c)
                    msg = f'q_c {qc:.4f}'+(f'({(g@cov@g)**.5:.4f})' if kind == 'saddle' else '')+f' P* {Ps:.2f}'
                print(f'R>={lo} q<{hi} {kind:7s} chi2 {2*best.cost:.1f}/{d} a {a:.2f} b {b:.2f} c {c:.2f} e {e:.2f} {msg}', flush=True)
