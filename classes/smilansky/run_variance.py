"""Step 1: number variance sigma^2(L) and S(k) for all classes; renewal shuffles as random-stack controls."""
import numpy as np, json, sys
sys.path.insert(0, __file__.rsplit('/', 1)[0])
from kak import *

N = 2 ** 21
rules = {'periodic': 0.5}
for p, q in [(2, 1), (3, 1), (3, 2), (4, 1), (5, 1), (5, 2), (4, 3), (5, 3), (6, 1), (5, 4), (6, 5)]:
    rules[f'({p},{q})'] = alpha_pq(p, q)
rules['generic a=0.3'] = 0.3
rules['generic a=0.1'] = 0.1
rng = np.random.default_rng(1)
Ls = np.unique(np.logspace(0, 4.5, 28).astype(int)).astype(float)
res = {}
for name, a in rules.items():
    x, gaps = kakutani(a, N)
    sets = {name: x}
    if name in ('generic a=0.3', '(2,1)', '(5,4)'):
        sets[name + ' shuffled'] = renewal(gaps, rng)
    for nm, xx in sets.items():
        v = number_variance(xx, Ls); k, S = structure_factor(xx)
        res[nm] = dict(alpha=a, n=len(xx), gapcv=float(gaps.std()), L=Ls.tolist(), var=v.tolist(),
                       k=k.tolist(), S=S.tolist())
        sl = np.polyfit(np.log(Ls[-10:]), np.log(np.maximum(v[-10:], 1e-9)), 1)[0]
        print(f'{nm:22s} n={len(xx):8d} var(L=1e1,1e3,3e4)={v[8]:.3g},{v[19]:.3g},{v[-1]:.3g} slope_hiL={sl:.2f}'
              f'  S(kmin)={S[0]:.3g} S(k~0.1)={S[np.argmin(abs(np.array(k)-0.1))]:.3g}', flush=True)
json.dump(res, open(__file__.rsplit('/', 1)[0] + '/results/variance.json', 'w'))
