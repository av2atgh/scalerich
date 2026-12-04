"""1D alpha-Kakutani point sets (junctions) and the observables used in the Smilansky applied-physics probe.

Generation: split [0, X) with rule (alpha left, 1-alpha right) while a piece is longer than the threshold s;
points = left endpoints, rescaled to unit density. Commensurate rules from (p, q): alpha = theta^-p,
1 - alpha = theta^-q, theta the root > 1 of x^p - x^(p-q) - 1.
"""
import numpy as np
from math import log
import numba


def theta_pq(p, q):
    c = np.zeros(p + 1); c[0] = 1; c[q] -= 1; c[p] -= 1
    r = np.roots(c); th = max(r.real[abs(r.imag) < 1e-9]); m = sorted(abs(r))[::-1]
    return th, m[1], log(m[1]) / log(th)


def alpha_pq(p, q):
    return theta_pq(p, q)[0] ** (-p)


def kakutani(alpha, N, phase=0.37):
    """Points with unit mean spacing, about N of them. phase moves the threshold inside one scale period."""
    a = alpha; H = -a * log(a) - (1 - a) * log(1 - a)
    s = 1.0 / (H * N) * np.exp(phase * log(1 - a))      # generic threshold
    x = np.array([0.0]); L = np.array([1.0]); done_x = []; done_L = []
    while len(x):
        big = L > s
        done_x.append(x[~big]); done_L.append(L[~big]); x = x[big]; L = L[big]
        x = np.concatenate([x, x + a * L]); L = np.concatenate([a * L, (1 - a) * L])
    x = np.concatenate(done_x); L = np.concatenate(done_L); o = np.argsort(x)
    x = x[o]; L = L[o]
    return x / L.mean(), L / L.mean()


def renewal(gaps, rng):
    """Same gaps, random order (a random stack with the same thickness distribution)."""
    g = rng.permutation(gaps); return np.concatenate([[0], np.cumsum(g)[:-1]])


def number_variance(x, Ls, nw=20000, rng=None):
    rng = rng or np.random.default_rng(0); out = []
    X = x[-1]
    for L in Ls:
        u = rng.random(nw) * (X - L)
        c = np.searchsorted(x, u + L) - np.searchsorted(x, u)
        out.append(c.var())
    return np.array(out)


def structure_factor(x, nbins=60, h=0.125):
    """S(k) from cloud-in-cell gridding + FFT, averaged in log k bins (smears Bragg peaks into weights)."""
    n = len(x); M = int(2 ** np.ceil(np.log2(x[-1] / h))); h = (x[-1] + 1) / M
    g = np.zeros(M); u = x / h; i = np.floor(u).astype(np.int64); f = u - i
    np.add.at(g, i % M, 1 - f); np.add.at(g, (i + 1) % M, f)
    F = np.fft.rfft(g); k = 2 * np.pi * np.fft.rfftfreq(M, d=h)
    w = np.sinc(k * h / (2 * np.pi)) ** 2                # CIC window
    S = np.abs(F) ** 2 / n / np.maximum(w, 1e-12) ** 2
    edges = np.logspace(np.log10(2 * np.pi / x[-1] * 3), np.log10(np.pi), nbins + 1)
    kc = np.sqrt(edges[1:] * edges[:-1]); Sb = np.array([S[(k >= edges[j]) & (k < edges[j + 1])].mean()
                                                        for j in range(nbins)])
    return kc, Sb


@numba.njit(cache=True)
def lyapunov(x, ks, gs):
    """Point scatterers at x: psi'' + k^2 psi = g(k) sum delta(x - x_j) psi, one g per k.
    Mass-loaded string: g = -m k^2 (Rayleigh, no low-k gap). Returns gamma(k) per unit length."""
    out = np.zeros(len(ks))
    for t in range(len(ks)):
        k = ks[t]; g = gs[t]; a = 1.0; b = 0.0; acc = 0.0                # a = psi, b = psi'/k
        for j in range(1, len(x)):
            d = x[j] - x[j - 1]; c = np.cos(k * d); s = np.sin(k * d)
            a, b = c * a + s * b, -s * a + c * b
            b += g / k * a
            n = np.sqrt(a * a + b * b); acc += np.log(n); a /= n; b /= n
        out[t] = acc / (x[-1] - x[0])
    return out


def pair_correlation(x, rmax=20.0, dr=0.05, nsample=200000):
    idx = np.arange(min(nsample, len(x) - 1000)); edges = np.arange(0, rmax + dr, dr); h = np.zeros(len(edges) - 1)
    j = idx.copy()
    for step in range(1, int(rmax * 4)):
        d = x[idx + step] - x[idx]; d = d[d < rmax]
        if not len(d): break
        h += np.histogram(d, edges)[0]
    return 0.5 * (edges[1:] + edges[:-1]), h / (len(idx) * dr)
