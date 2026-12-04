"""Step 2: is the super-Poissonian variance of generic splits intrinsic? Vary N and the threshold phase;
windows restricted to the middle half of the patch. Also log-periodic density drift with scale (Remark 2.6)."""
import numpy as np, sys
sys.path.insert(0, __file__.rsplit('/', 1)[0])
from kak import *

Ls = np.array([10, 100, 1000, 10000.]); Lf = np.unique(np.logspace(0, 4.3, 22).astype(int)).astype(float); store = {}
def mid_var(x, Ls, rng):
    X = x[-1]; out = []
    for L in Ls:
        u = X / 4 + rng.random(20000) * (X / 2 - L)
        out.append((np.searchsorted(x, u + L) - np.searchsorted(x, u)).var())
    return np.array(out)
rng = np.random.default_rng(2)
for name, a in [('generic a=0.3', 0.3), ('(5,4)', alpha_pq(5, 4)), ('(2,1)', alpha_pq(2, 1))]:
    for N in (2 ** 19, 2 ** 21, 2 ** 23):
        for ph in (0.0, 0.5):
            x, _ = kakutani(a, N, phase=ph)
            print(f'{name:14s} N=2^{int(np.log2(N))} phase={ph}: var(L=10,1e2,1e3,1e4) = {np.round(mid_var(x, Ls, rng), 1)}', flush=True)
            store[f'{name}|{int(np.log2(N))}|{ph}'] = dict(L=Lf.tolist(), var=mid_var(x, Lf, rng).tolist())

import json; json.dump(store, open(__file__.rsplit('/', 1)[0] + '/results/robust.json', 'w'))

# density of a subtree of a piece of length l (threshold units): n(l) H / l - 1, vs ln l  (Remark 2.6 error term)
from functools import lru_cache
for a in (0.3, alpha_pq(5, 4)):
    H = -a * np.log(a) - (1 - a) * np.log(1 - a)
    ls = np.exp(np.linspace(np.log(20), np.log(2e5), 4000))
    # n(l) = 1 if l <= 1 else n(a l) + n((1-a) l): evaluate by the same level-wise split
    def count(l):
        L = np.array([l]); c = 0
        while len(L):
            big = L > 1; c += (~big).sum(); L = L[big]; L = np.concatenate([a * L, (1 - a) * L])
        return c
    eps = np.array([count(l) * H / l - 1 for l in ls[::40]])
    lsub = ls[::40]
    print(f'a={a:.4f}: eps(l) = nH/l - 1, l from 20 to 2e5: rms per decade',
          [round(float(np.sqrt(np.mean(eps[(lsub > 10 ** d) & (lsub < 10 ** (d + 1))] ** 2))), 4) for d in range(1, 5)])
    np.save(__file__.rsplit('/', 1)[0] + f'/results/eps_a{a:.3f}.npy', np.c_[lsub, eps])
