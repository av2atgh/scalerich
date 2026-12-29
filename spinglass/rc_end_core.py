"""crossing line r_c(q) with bootstrap errors, for the figure (estimator of rc_end.py)"""
import numpy as np
from rc_fit import D
r = np.linspace(0, .6, 121)
def est(d, lo):
    Rs = [R for R in d if R >= lo]; x = np.log(Rs); P = np.array([np.searchsorted(d[R], r, side='right')/len(d[R]) for R in Rs]); n = np.array([len(d[R]) for R in Rs])[:, None]
    p = np.clip(P, .02, .98); w = n/(p*(1-p)); X = x[:, None]-(w*x[:, None]).sum(0)/w.sum(0); s = (w*X*P).sum(0)/(w*X**2).sum(0); s = np.convolve(np.pad(s, 4, 'edge'), np.ones(9)/9, 'valid')
    k = np.argmin(np.where((P[0] < .8) & (r > .02), s, 9)); z = np.flatnonzero((s[:-1] < 0) & (s[1:] >= 0) & (np.arange(120) >= k)); return s[k], r[k], (np.interp(0, s[z[0]:z[0]+2], r[z[0]:z[0]+2]) if len(z) else np.nan)
def line(lo=64, nb=200):
    g = np.random.default_rng(0); L = []
    for q, d in D.items():
        b = np.array([est({R: np.sort(g.choice(x, len(x))) for R, x in d.items()}, lo)[2] for _ in range(nb)])
        if np.isnan(b).mean() < .1: L.append((q, est(d, lo)[2], np.nanstd(b)))
    return L
