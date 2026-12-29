"""crossings of the exact domain-wall free energy, p>0: median and mean of D(T), successive sizes; T of the crossing = 1/kappa_c(R,2R)"""
import glob, re, numpy as np
g = np.random.default_rng(0); D = {}
for f in glob.glob('results/ferro_*.npz'):
    r, R = f.split('_')[1:3]; z = np.load(f); D.setdefault(r, {}).setdefault(int(R), []).append(z['D']); T = z['T']
def cross(a, b):
    d = np.log(np.maximum(b, 1e-12))-np.log(np.maximum(a, 1e-12)); i = [k for k in range(len(T)-1) if d[k] > 0 >= d[k+1] and a[k] > 1e-6]
    if not i: return np.inf if d[-1] > 0 else 0
    k = i[0]; return np.exp(np.interp(0, [-d[k], -d[k+1]], np.log(T[k:k+2])))
for r in sorted(D):
    X = {R: np.concatenate(v) for R, v in sorted(D[r].items())}; X = {R: x[np.isfinite(x).all(1)] for R, x in X.items()}; Rs = list(X); print('\n'+r, 'n', {R: len(x) for R, x in X.items()})
    for nm, f in (('median', lambda x: np.median(x, 0)), ('mean', lambda x: x.mean(0))):
        print(' ', nm, 'crossings T:', '; '.join(f'{a}-{b}: {cross(f(X[a]), f(X[b])):.2f} [{np.percentile(q, 16):.2f},{np.percentile(q, 84):.2f}]' for a, b in zip(Rs, Rs[1:]) for q in [[cross(f(X[a][g.integers(0, len(X[a]), len(X[a]))]), f(X[b][g.integers(0, len(X[b]), len(X[b]))])) for _ in range(200)]]))
    for R in Rs: t = [np.median(x) for x in [np.array([np.exp(np.interp(-1, -d, np.log(T))) if d[0] > 1 > d[-1] else (T[0] if d[0] <= 1 else T[-1]) for d in X[R]])]]; print(f'  R {R} median over samples of the T where D=1: {t[0]:.2f}', 'median D', np.median(X[R], 0).round(2))
