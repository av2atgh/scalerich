"""Two-layer golden chain: topological bound states in the continuum (TBIC) test.
Layer = 1D golden r-splitting (r = tau^-2, largest-first to eps): two spacings S, L (ratio tau).
Tight binding on split points, hopping t_S = 1, t_L = w. Stack two identical layers with uniform
interlayer hopping c: even/odd sectors H1 +- c (layer-swap mirror).
 A. word check (Sturmian / Fibonacci), gaps and IDOS gap labels {m/tau} mod 1
 B. phason: windows of a long word -> edge states sweep across the gaps (spectral flow)
 C. stack + wide-band lead on the right end of both layers: complex eigenvalues; edge mode of one
    sector placed in the other sector's band (BIC) vs gap (ordinary bound state); width vs layer
    detuning delta (breaks the swap mirror). -> results/tbic_golden.json"""
import json, numpy as np
from oned import split_points

tau = (1 + 5 ** 0.5) / 2
W = 0.5          # t_L / t_S
EDGE = 0.1       # edge window (fraction of sites)

def word(eps):
    x = split_points(tau ** -2, eps); d = np.diff(x)
    u = np.unique(np.round(d / d.max(), 6))
    return (d > d.min() * 1.3).astype(int), u        # 1 = L, 0 = S

def fib_word(n):
    a, b = [0], [1]                                   # S, L ; L -> L S, S -> L
    while len(b) < n: a, b = b, b + a
    return np.array(b[:n])

def H_chain(w01, scale=1.0):
    t = np.where(w01 == 1, W, 1.0) * scale
    return np.diag(t, 1) + np.diag(t, -1)

def edge_weight(v, n, side='L'):
    k = max(1, int(EDGE * n)); p = np.abs(v) ** 2
    return p[:k].sum() / p.sum() if side == 'L' else p[-k:].sum() / p.sum()

def gaps(E, n_top=4):
    d = np.diff(E); idx = np.argsort(d)[::-1][:n_top]
    return sorted([(E[i], E[i + 1], (i + 1) / len(E)) for i in idx])

def stack(H1, c, delta, gam):
    n = len(H1); I = np.eye(n)
    xi = np.random.default_rng(1).uniform(-1, 1, n)   # layer-2 on-site detuning (breaks the swap)
    H = np.block([[H1, c * I], [c * I, H1 + delta * np.diag(xi)]]).astype(complex)
    H[n - 1, n - 1] -= 0.5j * gam; H[2 * n - 1, 2 * n - 1] -= 0.5j * gam
    return H

if __name__ == '__main__':
    out = {}
    # A. word and gap labels
    w, u = word(1e-3)
    n = len(w); fw = fib_word(n + 50)
    match = max(np.mean(w == fw[s:s + n]) for s in range(50))
    matchR = max(np.mean(w[::-1] == fw[s:s + n]) for s in range(50))
    E = np.linalg.eigvalsh(H_chain(w))
    G = gaps(E)
    lab = [(g[2], min(((m / tau) % 1, m) for m in range(-8, 9) if abs((m / tau) % 1 - g[2]) < 0.02)
            if any(abs((m / tau) % 1 - g[2]) < 0.02 for m in range(-8, 9)) else None) for g in G]
    out['A'] = dict(N=int(n), lengths=u.tolist(), fib_match=float(max(match, matchR)),
                    gaps=[dict(lo=g[0], hi=g[1], idos=g[2], label=l[1]) for g, l in zip(G, lab)])
    print('A', out['A'])

    # B. phason sweep: windows of a long golden word
    long = word(1e-5)[0]; n = 300; flow = []
    G = gaps(np.linalg.eigvalsh(H_chain(long[:n])), 4)
    for s in range(0, 600, 3):
        Hs = H_chain(long[s:s + n]); E, V = np.linalg.eigh(Hs)
        for lo, hi, _ in G:
            m = (E > lo + 0.02) & (E < hi - 0.02)
            for j in np.where(m)[0]:
                flow.append(dict(s=s, E=float(E[j]), gap=[lo, hi],
                                 wL=float(edge_weight(V[:, j], n, 'L')), wR=float(edge_weight(V[:, j], n, 'R'))))
    out['B'] = dict(n=n, gaps=[g[:2] for g in G], states=flow)
    for lo, hi, _ in G:
        es = [f for f in flow if f['gap'] == [lo, hi] and f['wL'] > 0.5]
        if es:
            Es = np.array([f['E'] for f in es])
            print('B gap %.3f..%.3f  left-edge states %d  E covers %.0f%% of gap' %
                  (lo, hi, len(es), 100 * (Es.max() - Es.min()) / (hi - lo)))

    # C. stack: choose a window with a left-edge state in the largest gap
    n = 300; G0 = gaps(np.linalg.eigvalsh(H_chain(long[:n])), 1)[0]
    best = None
    for s in range(0, 600, 3):
        E, V = np.linalg.eigh(H_chain(long[s:s + n]))
        for j in np.where((E > G0[0]) & (E < G0[1]))[0]:
            wl = edge_weight(V[:, j], n, 'L')
            if wl > 0.9 and abs(E[j] - (G0[0] + G0[1]) / 2) < 0.3 * (G0[1] - G0[0]):
                if best is None or wl > best[2]: best = (s, E[j], wl)
    s, E0, wl = best; H1 = H_chain(long[s:s + n]); E1 = np.linalg.eigvalsh(H1); n = len(H1)
    print('C window s=%d edge state E0=%.4f wL=%.3f' % (s, E0, wl))
    # even sector E0 + c, odd sector E1 - c: the edge mode sits in the odd continuum when E0 + 2c is in a band of H1
    def edge_mode(c, delta):
        ev, V = np.linalg.eig(stack(H1, c, delta, 1.0)); P = np.abs(V) ** 2; k = max(1, int(EDGE * n))
        wl = (P[:k].sum(0) + P[n:n + k].sum(0)) / P.sum(0)
        j = int(np.argmax(wl - 10 * np.abs(ev.real - (E0 + c))))
        return float(ev[j].real), float(-2 * ev[j].imag), float(wl[j])
    res = []
    for c in np.round(np.arange(0.02, 1.0, 0.02), 3):      # scan: target E0 + 2c across gap and bands
        tgt = E0 + 2 * c; gapped = any(lo < tgt < hi for lo, hi in out['B']['gaps'])
        for delta in (0.0, 0.01, 0.03, 0.1):
            E, wd, wl = edge_mode(c, delta)
            res.append(dict(c=float(c), target=float(tgt), in_gap=bool(gapped), delta=delta, E=E, width=wd, wL=wl))
        print('C c=%.2f E0+2c=%+.3f %s  width(delta=0, .01, .03, .1) = %s' % (c, tgt, 'gap ' if gapped else 'band',
              ' '.join('%.1e' % r['width'] for r in res[-4:])))
    out['C'] = dict(s=s, E0=float(E0), gap=list(G0), results=res)
    json.dump(out, open('results/tbic_golden.json', 'w'), indent=1)
