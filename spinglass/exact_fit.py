"""python exact_fit.py sign : scaling of the domain-wall free energy, y = <|dF|>/T = f(T R^(1/nu)) (T_SG=0), and with T_SG free. errors: bootstrap over samples (temperatures of a sample kept together)"""
import sys, glob, numpy as np
from scipy.optimize import least_squares
sign = sys.argv[1] if len(sys.argv) > 1 else 'af'; g = np.random.default_rng(1); D = {}
from cells import partition
for f in glob.glob(f'results/exact_{sign}_*.npz'):
    z = np.load(f); R, k0 = int(f.split('_')[-2]), int(f.split('_')[-1][:-4]); T = z['T']; X = z['dF']
    span = np.array([((b := partition(R, R*10**5+k0+k))[:, 1]-b[:, 0] == R).any() for k in range(len(X))])      # a cell around the cylinder touches itself: trivial energy
    print('R', R, 'samples with a spanning cell', span.sum(), 'of', len(X)); D.setdefault(R, []).append(X[~span])
D = {R: np.concatenate(v) for R, v in sorted(D.items())}; Rs = np.array(list(D))
Tmin = lambda R: .16 if R <= 16 else .23      # rounding error (mirror test)
q = lambda X: np.abs(X).mean(0)          # samples with a NaN at a used temperature are dropped (count printed)
for R in D: ok = np.isfinite(D[R][:, (T == 0) | (T > Tmin(R))]).all(1); print('R', R, 'dropped', (~ok).sum(), 'of', len(ok)) if not ok.all() else 0; D[R] = D[R][ok]
def table(D): return {R: (q(X), np.abs(X).std(0)/len(X)**.5) for R, X in D.items()}
def points(B, lo, Thi): return [(R, t, B[R][0][i]/t, B[R][1][i]/B[R][0][i]) for R in B if R >= lo for i, t in enumerate(T) if Tmin(R) < t < Thi]
MODELS = {'T_SG=0': ((.28,), lambda p, t: t), 'T_SG=0 + T^2': ((.28, 0.), lambda p, t: t*np.exp(p[1]*t)), 'T_SG free': ((.3, .02), lambda p, t: t-p[1]), 'T_SG free + T^2': ((.28, 0., 0.), lambda p, t: (t-p[1])*np.exp(p[2]*t))}
def fit(B, lo, Thi, name, deg=4, p0=None):
    """ln y = polynomial in ln(u R^(1/nu)); u = T, or T(1+cT..) (analytic correction of the scaling field), or T-T_SG"""
    R, t, y, e = np.array(points(B, lo, Thi)).T; Y = np.log(y); start, u = MODELS[name]
    def res(p):
        x = (np.log(R)*p[0]+np.log(np.maximum(u(p, t), 1e-3)))/2; V = np.vander(x, deg+1)/e[:, None]; return V@np.linalg.lstsq(V, Y/e, rcond=None)[0]-Y/e
    s = least_squares(res, start if p0 is None else p0); return s.x, 2*s.cost, len(Y)-deg-1-len(s.x)
B = table(D); print(sign, 'samples', {R: len(X) for R, X in D.items()}); print('T      '+' '.join(f'{t:7.2f}' for t in T))
for R in Rs: print(f'R={R:3d}  '+' '.join(f'{m:7.3f}' if t == 0 or t > Tmin(R) else '      -' for t, m in zip(T, B[R][0])))
for Thi in (.7, 1., 1.4):
    for lo in (8, 12, 16):
        for nm in MODELS:
            p, c, d = fit(B, lo, Thi, nm); b = np.array([fit(table({R: X[g.integers(0, len(X), len(X))] for R, X in D.items()}), lo, Thi, nm, p0=p)[0] for _ in range(60)]); e = (np.percentile(b, 84, 0)-np.percentile(b, 16, 0))/2
            print(f'T<{Thi:.1f} R>={lo:2d} {nm:16s} 1/nu {p[0]:.3f}({e[0]:.3f})'+''.join(f'  {k} {v:+.3f}({w:.3f})' for k, v, w in zip(('T_SG', 'c') if 'free' in nm else ('c',), p[1:], e[1:]))+f'  chi2 {c:.1f}/{d}', flush=True)
