"""Step 4: exact localization length 1/gamma at low k (mass-loaded string, m = 1), sample dependence of the generic
split (three threshold phases), and pair correlation g(r) vs the random stack with the same gaps (Remark 2.8)."""
import numpy as np, json, sys
sys.path.insert(0, __file__.rsplit('/', 1)[0])
from kak import *

m = 10.0; N = 2 ** 22
ks = np.logspace(np.log10(0.001), np.log10(0.05), 12); gs = -m * ks ** 2
rng = np.random.default_rng(4); res = {}
cases = [('generic a=0.3 ph0', 0.3, 0.0), ('generic a=0.3 ph.37', 0.3, 0.37), ('generic a=0.3 ph.7', 0.3, 0.7),
         ('(5,4)', alpha_pq(5, 4), 0.37), ('(4,1)', alpha_pq(4, 1), 0.37)]
print('k:', ' '.join(f'{k:7.4f}' for k in ks))
for name, a, ph in cases:
    x, gaps = kakutani(a, N, phase=ph)
    sets = {name: x}
    if name.startswith('generic') and ph == 0.37 or name == '(5,4)':
        sets[name + ' shuffled'] = renewal(gaps, rng)
    for nm, xx in sets.items():
        gam = lyapunov(xx, ks, gs); kS, S = structure_factor(xx, nbins=60); Sb = np.interp(2 * ks, kS, S)
        res[nm] = dict(k=ks.tolist(), gamma=gam.tolist(), S2k=Sb.tolist(), L=float(xx[-1]))
        print(f'{"  Born":28s}', ' '.join(f'{np.log10(8 / (m * m * k * k * s)):7.2f}' for k, s in zip(ks, Sb)))
        print(f'{nm:28s}', ' '.join(f'{np.log10(1 / max(abs(v), 1e-12)):7.2f}' for v in gam), flush=True)
print(f'sample length ~ {res["(4,1)"]["L"]:.2e} (log10 {np.log10(res["(4,1)"]["L"]):.2f}): larger 1/gamma is a floor')
json.dump(res, open(__file__.rsplit('/', 1)[0] + '/results/lyap3.json', 'w'))
