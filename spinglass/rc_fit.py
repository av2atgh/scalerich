"""python rc_fit.py : crossings of P(R; r) between sizes, r_c(q); logit slope with ln R at each r. Bootstrap errors."""
import glob, numpy as np
g = np.random.default_rng(0); D = {}
for f in sorted(glob.glob('results/rc_*.npz')):
    z = np.load(f); q = float(f.split('_')[1])
    for R in z.files: D.setdefault(q, {}).setdefault(int(R), []).append(z[R])
D = {q: {R: (lambda x: np.sort(x[x >= 0]))(np.concatenate(v)) for R, v in sorted(d.items())} for q, d in sorted(D.items())}
r = np.linspace(0, .7, 701); P = lambda x: np.searchsorted(x, r, side='right')/len(x)
def cross(a, b):
    """largest r below which P falls with R, i.e. first upward crossing of P_b-P_a from the right; 0 if P_b > P_a down to r=0"""
    d = P(b)-P(a); m = (P(a) > .02) & (P(a) < .98) & (P(b) < .995); k = np.flatnonzero(m & (d < 0)); return r[k[-1]] if len(k) else 0.
if __name__ == '__main__':
    for q, d in D.items():
        Rs = list(d); print(f'\nq {q}', 'n', {R: len(x) for R, x in d.items()}); i = [int(round(v*1000)) for v in (0, .02, .05, .1, .15, .2, .3, .4, .5)]
        print('   r      '+' '.join(f'{r[k]:6.2f}' for k in i)); [print(f'   R {R:5d} '+' '.join(f'{v:6.3f}' for v in P(x)[i])) for R, x in d.items()]
        for a, b in ((32, 128), (64, 256), (128, 512), (256, 1024)):
            if a in d and b in d:
                bs = [cross(g.choice(d[a], len(d[a])), g.choice(d[b], len(d[b]))) for _ in range(200)]; c = cross(d[a], d[b]); print(f'   crossing {a}-{b}: r_c {c:.3f} [{np.percentile(bs, 16):.3f},{np.percentile(bs, 84):.3f}] P there {np.interp(c, r, P(d[a])):.3f}')
