"""python rc_end.py [Rmin] : end of the crossing line.
s(r) = slope of P with ln R (weighted, R >= Rmin). r_c(q) = where s changes sign (upper zero, s fitted by a cubic near its minimum/zero).
s_min(q) = lowest value of s over r > 0: negative while an unstable point exists, so its zero is q_c, and the r of the minimum is r*.
Then r_c = r* + A (q_c-q)^(1/2) fitted to the line, with q_c, r*, A free."""
import sys, warnings, numpy as np; warnings.simplefilter('ignore')
from scipy.optimize import least_squares
from rc_fit import D
lo = int(sys.argv[1]) if len(sys.argv) > 1 else 64; g = np.random.default_rng(0); r = np.linspace(0, .6, 121)
def slope(d):
    Rs = [R for R in d if R >= lo]; x = np.log(Rs); P = np.array([np.searchsorted(d[R], r, side='right')/len(d[R]) for R in Rs]); n = np.array([len(d[R]) for R in Rs])[:, None]
    p = np.clip(P, .02, .98); w = n/(p*(1-p)); xm = (w*x[:, None]).sum(0)/w.sum(0); return (w*(x[:, None]-xm)*P).sum(0)/(w*(x[:, None]-xm)**2).sum(0), P
def est(d):
    s, P = slope(d); s = np.convolve(np.pad(s, 4, 'edge'), np.ones(9)/9, 'valid'); k = np.argmin(np.where((P[0] < .8) & (r > .02), s, 9)); z = np.flatnonzero((s[:-1] < 0) & (s[1:] >= 0) & (np.arange(120) >= k)); return s[k], r[k], (np.interp(0, s[z[0]:z[0]+2], r[z[0]:z[0]+2]) if len(z) else np.nan)
B = {}
for q, d in D.items():
    b = np.array([est({R: np.sort(g.choice(x, len(x))) for R, x in d.items()}) for _ in range(200)]); e = est(d); B[q] = (e, np.nanstd(b, 0), np.isnan(b[:, 2]).mean())
    print(f'q {q:.4f} s_min {e[0]:+.4f}({np.std(b[:,0]):.4f}) at r {e[1]:.2f}({np.std(b[:,1]):.2f})  r_c {e[2]:.3f}({np.nanstd(b[:,2]):.3f}) no crossing in {np.isnan(b[:,2]).mean():.2f} of bootstraps', flush=True)
qs = np.array([q for q in B if q >= .02]); y = np.array([B[q][0][0] for q in qs]); e = np.array([B[q][1][0] for q in qs])
for deg in (1, 2):
    for hi in (.0401, .0451, .0501):
        m = qs < hi
        if m.sum() <= deg+1: continue
        def zero(y): c = np.polyfit(qs[m], y[m], deg, w=1/e[m]); z = [v.real for v in np.roots(c) if abs(v.imag) < 1e-9 and .01 < v.real < .08]; return min(z, key=lambda v: abs(v-.037)) if z else np.nan
        c = np.polyfit(qs[m], y[m], deg, w=1/e[m]); print(f's_min=0: degree {deg}, q<{hi:.3f}: q_c {zero(y):.4f}({np.nanstd([zero(y+e*g.normal(size=len(y))) for _ in range(300)]):.4f}) chi2 {(((np.polyval(c, qs)-y)/e)[m]**2).sum():.1f}/{m.sum()-deg-1}')
L = [(q, B[q][0][2], max(B[q][1][2], .001)) for q in B if B[q][2] < .1]; Q, Y, E = np.array(L).T
for mn in (0, .005):
    m = Q >= mn; f = lambda p, Y=Y: ((p[1]+p[2]*np.sqrt(np.maximum(p[0]-Q, 0))-Y)/E)[m]; s = least_squares(f, [.04, .15, 1.8]); bs = np.array([least_squares(f, s.x, args=(Y+E*g.normal(size=len(Y)),)).x for _ in range(200)]); print(f'r_c = r* + A sqrt(q_c-q), q>={mn}: q_c {s.x[0]:.4f}({bs[:,0].std():.4f}) r* {s.x[1]:.3f}({bs[:,1].std():.3f}) A {s.x[2]:.2f} chi2 {2*s.cost:.1f}/{m.sum()-3}')
