"""Step 3: wave localization on a string loaded with point masses m at the junctions (k in units of density).
gamma(k) exact (transfer matrices) vs Born gamma = m^2 k^2 S(2k) / 8."""
import numpy as np, json, sys
sys.path.insert(0, __file__.rsplit('/', 1)[0])
from kak import *

m = 0.2; N = 2 ** 22
ks = np.logspace(np.log10(0.01), np.log10(1.5), 30); gs = -m * ks ** 2
rules = {'periodic': 0.5, '(2,1)': alpha_pq(2, 1), '(4,1)': alpha_pq(4, 1), '(5,1)': alpha_pq(5, 1),
         '(5,3)': alpha_pq(5, 3), '(5,4)': alpha_pq(5, 4), 'generic a=0.3': 0.3}
rng = np.random.default_rng(3); res = {}
for name, a in rules.items():
    x, gaps = kakutani(a, N)
    sets = {name: x}
    if name in ('generic a=0.3', '(2,1)'): sets[name + ' shuffled'] = renewal(gaps, rng)
    for nm, xx in sets.items():
        gam = lyapunov(xx, ks, gs); kS, S = structure_factor(xx, nbins=80)
        Sb = np.interp(2 * ks, kS, S); born = m ** 2 * ks ** 2 * Sb / 8
        res[nm] = dict(k=ks.tolist(), gamma=gam.tolist(), born=born.tolist(), L=float(xx[-1]))
        sel = [0, 5, 10, 15, 20]
        print(f'{nm:22s} log10(1/gamma) at k={np.round(ks[sel], 3)}: {np.round(np.log10(1 / np.abs(gam[sel])), 1)}  born/exact {np.round(born[sel] / gam[sel], 2)}', flush=True)
json.dump(res, open(__file__.rsplit('/', 1)[0] + '/results/lyap.json', 'w'))
