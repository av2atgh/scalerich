"""python theta_fit.py [rule ...]: dE(R) without spanning cells, mean and median; theta from sizes >= lo"""
import sys, glob, numpy as np
g = np.random.default_rng(0); names = sorted({'_'.join(f.split('_')[1:3]) for f in glob.glob('results/theta_*.npz')})
for nm in names:
    if len(sys.argv) > 1 and nm.split('_')[0] not in sys.argv[1:]: continue
    D = {}
    for f in glob.glob(f'results/theta_{nm}_*.npz'):
        z = np.load(f)
        for R in z.files: D.setdefault(int(R), []).append(z[R])
    D = {R: np.concatenate(v) for R, v in sorted(D.items())}; print('\n'+nm)
    for R, X in D.items():
        k = X[:, 1] == 0; d = X[k, 0]; print(f'  R {R:4d} n {len(X):6d} span {1-k.mean():.3f} | dE all {X[:,0].mean():7.3f} | no span: mean {d.mean():.3f}({d.std()/len(d)**.5:.3f}) median {np.median(d):.3f} | cells/R^2 {X[:,2].mean()/R**2:.3f} wall/R^2 {X[:,3].mean()/R**2:.3f}')
    for q, fn in (('mean', np.mean), ('median', np.median)):
        for lo in (8, 16, 24, 32):
            Rs = [R for R in D if R >= lo and (D[R][:, 1] == 0).sum() > 30]
            if len(Rs) < 3: continue
            C = [D[R][D[R][:, 1] == 0, 0] for R in Rs]; bs = np.array([[np.log(fn(c[g.integers(0, len(c), len(c))])) for c in C] for _ in range(200)]); y = np.log([fn(c) for c in C]); w = 1/bs.std(0); x = np.log(Rs)
            f1 = lambda y: np.polyfit(x, y, 1, w=w); p = f1(y); print(f'  {q:6s} R>={lo:2d}: theta {p[0]:+.3f}({np.std([f1(b)[0] for b in bs]):.3f}) chi2 {(((y-np.polyval(p, x))*w)**2).sum():.1f}/{len(Rs)-2}')
