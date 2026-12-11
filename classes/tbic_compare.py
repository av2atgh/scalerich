"""Compare splitting constructions as layers of the two-layer TBIC stack (see tbic_golden.py).
Layer: 1D r-splitting to eps, sites at split points, hopping t = (l_ref/l)^a, l_ref = 10th
percentile spacing, a = ln2/ln tau so golden gives t_L/t_S = 1/2. Reference: SSH dimer chain (1, 1/2).
Per construction: largest gap / bandwidth; edge mode in it (participation length); stack with c putting
E0 + 2c in the densest part of the spectrum; at layer detuning delta, median width of the edge mode and of
the continuum states near it (radiation contrast). -> results/tbic_compare.json"""
import json, numpy as np
from oned import split_points
from pisot import theta
tau = (1 + 5 ** .5) / 2; APOW = np.log(2) / np.log(tau); NS = 300; EDGE = 0.1

def split_random(eps, rng):
    pts = [0., 1.]; st = [(0., 1.)]
    while st:
        a, L = st.pop()
        if L <= eps: continue
        c = a + rng.uniform() * L; pts.append(c); st += [(a, c - a), (c, a + L - c)]
    return np.sort(pts)

def chain_t(x):
    d = np.diff(x); ref = np.percentile(d, 10); return np.minimum(1.0, (ref / d) ** APOW)

def H(t): return np.diag(t, 1) + np.diag(t, -1)

def pick_window(tt, n=NS):
    """window with the most edge-localised mode inside the largest gap of the windowed spectrum"""
    best = None
    for s in range(0, min(len(tt) - n, 900), 3):
        E, V = np.linalg.eigh(H(tt[s:s + n])); d = np.diff(E)
        i = np.argmax(d[5:-5]) + 5; lo, hi = E[i], E[i + 1]
        # the in-gap mode is an eigenstate: look for a level splitting the gap, i.e. gap with one level inside
        d2 = d[i - 1] + d[i] if False else None
        k = int(EDGE * (n + 1)); P = V ** 2; w = P[:k].sum(0)   # left edge only (lead on the right)
        # candidate modes: strongly edge-localised and spectrally isolated (both neighbour gaps > 3 mean spacings)
        ms = np.mean(d)
        for j in range(1, len(E) - 1):
            if w[j] > 0.9 and min(E[j] - E[j - 1], E[j + 1] - E[j]) > 3 * ms:
                gap = E[j + 1] - E[j - 1]
                if best is None or gap > best[3]: best = (s, j, float(E[j]), float(gap), float(w[j]))
    return best

def leak(H1, j, E0, deltas=(0.003, 0.01, 0.03), seeds=12):
    n = len(H1); E1 = np.linalg.eigvalsh(H1); k = int(EDGE * n); ms = np.mean(np.diff(E1))
    # densest region: target where the local level spacing is smallest, away from E0
    # target: the most radiating level of the single chain with the lead (largest width), away from E0
    M1 = H1.astype(complex); M1[n - 1, n - 1] -= .5j; e1 = np.linalg.eigvals(M1)
    wid = -2 * e1.imag; er = e1.real; grid = np.linspace(er.min(), er.max(), 200); best = (0, None)
    for g in grid:   # window of half-width 0.05 with the largest median width, away from E0
        m = np.abs(er - g) < 0.05
        if m.sum() >= 5 and abs(g - E0) > 0.2 and np.median(wid[m]) > best[0]: best = (np.median(wid[m]), g)
    res_single, tgt = float(best[0]), float(best[1])
    c = (tgt - E0) / 2; I = np.eye(n); res = {}
    for dl in deltas:
        we, wc = [], []
        for sd in range(seeds):
            xi = np.random.default_rng(sd).uniform(-1, 1, n)
            M = np.block([[H1, c * I], [c * I, H1 + dl * np.diag(xi)]]).astype(complex)
            M[n - 1, n - 1] -= .5j; M[2 * n - 1, 2 * n - 1] -= .5j
            ev, V = np.linalg.eig(M); P = np.abs(V) ** 2
            wl = (P[:k].sum(0) + P[n:n + k].sum(0)) / P.sum(0)
            jj = np.argmax(wl - 10 * np.abs(ev.real - (E0 + c)))
            we.append(max(-2 * ev[jj].imag, 1e-17))
            near = (np.abs(ev.real - ev[jj].real) < 0.05) & (wl < 0.5)
            wc.append(np.median(-2 * ev[near].imag))
        res[dl] = (float(np.median(we)), float(np.median(wc)))
    res['single_max_width'] = res_single
    return float(c), float(tgt), res

cases = {f'({p},{q})': theta(p, q)[0] ** -p for p, q in [(2, 1), (3, 1), (4, 1), (3, 2), (4, 3), (5, 3), (5, 1)]}
cases['r=0.3'] = 0.3
out = {}
rng = np.random.default_rng(0)
layers = {k: chain_t(split_points(r, 1e-4)) for k, r in cases.items()}
layers['random'] = chain_t(split_random(3e-4, rng))
layers['SSH'] = np.tile([1.0, 0.5], 600)
for nm, tt in layers.items():
    E = np.linalg.eigvalsh(H(tt[:NS])); bw = E[-1] - E[0]; d = np.diff(E)
    G = float(np.sort(d)[-1] / bw)
    b = pick_window(tt)
    if b is None: print(nm, 'no isolated edge mode'); out[nm] = dict(gap=G); continue
    s, j, E0, gap, w = b; H1 = H(tt[s:s + NS]); Ev, V = np.linalg.eigh(H1)
    pn = float(1 / (V[:, j] ** 4).sum())
    c, tgt, res = leak(H1, j, E0)
    out[nm] = dict(gap=G, edge_gap=gap / bw, E0=E0, wedge=w, PN=pn, c=c, target=tgt,
                   leak={str(k): v for k, v in res.items()}, nlen=int(len(np.unique(np.round(tt, 6)))))
    print('%-8s lengths %4d  maxgap/bw %.3f  edge-mode gap/bw %.3f  PN %5.1f  ' % (nm, out[nm]['nlen'], G, gap / bw, pn) +
          'cont0 %.1e  ' % res.pop('single_max_width') +
          '  '.join('d=%g: edge %.1e cont %.1e' % (k, *v) for k, v in res.items()), flush=True)
json.dump(out, open('results/tbic_compare.json', 'w'), indent=1)
