"""shape of f_c(q): r* + A d^(1/2) + B d (merging fixed points, analytic correction), d = q_c-q; against a line reaching f=0 or ending smoothly (polynomials in q, no singular end). scan over q_c"""
import numpy as np, sys
from rc_end_core import line
g = np.random.default_rng(0)
for lo in (64, 128):
    L = [x for x in line(lo)]; q, y, e = np.array(L).T; e = np.hypot(e, .001); print('Rmin', lo, 'points', [(a, round(b, 3), round(c, 4)) for a, b, c in L])
    for mn in (0, .0099):
        m = q >= mn; Q, E = q[m], e[m]
        def scan(Y, qs=np.arange(max(Q)+.0001, .06, .0001)):
            b = (np.inf,)
            for c in qs: d = c-Q; V = np.stack([0*d+1, d**.5, d], 1)/E[:, None]; p = np.linalg.lstsq(V, Y/E, rcond=None)[0]; b = min(b, (((V@p-Y/E)**2).sum(), c, *p))
            return b
        s = scan(y[m]); v = np.array([scan(y[m]+E*g.normal(size=len(E))) for _ in range(200)]); f = scan(y[m], [.031]); ok = v[:, 0] < np.inf
        print(f' q>={mn}: q_c {s[1]:.4f} [{np.percentile(v[:,1],16):.4f},{np.percentile(v[:,1],84):.4f}] f* {s[2]:.3f} [{np.percentile(v[:,2],16):.3f},{np.percentile(v[:,2],84):.3f}] A {s[3]:.2f} B {s[4]:.1f} chi2 {s[0]:.1f}/{m.sum()-4} | q_c=.031: f* {f[2]:.3f} A {f[3]:.2f} B {f[4]:.1f} chi2 {f[0]:.1f}/{m.sum()-3}')
        for deg in (1, 2, 3): p = np.polyfit(Q, y[m], deg, w=1/E); print(f'   polynomial degree {deg}: chi2 {(((np.polyval(p,Q)-y[m])/E)**2).sum():.1f}/{m.sum()-deg-1}, f at .031 {np.polyval(p,.031):.3f}, f=0 at q {min([z.real for z in np.roots(p) if abs(z.imag)<1e-9 and z.real>0], default=np.nan):.3f}')
