"""crossings of the median of D and of the mean of r=tanh(D/2), pairs R,2R; errors: bootstrap over partitions"""
import glob, numpy as np
def load(kind, R):
    f = sorted(glob.glob(f'results/tm_{kind}_{R}_*.npz')); return (np.load(f[0])['K'], np.concatenate([np.load(x)['D'] for x in f])) if f else (None, None)
est = {'median D': lambda D: np.median(D.transpose(0, 2, 1).reshape(-1, D.shape[1]), 0), 'mean r': lambda D: np.arctanh(np.tanh(np.minimum(D, 60)/2).mean((0, 2)))*2}
def pair(KA, A, KB, B, f):
    a, b = (np.polyfit(K-.351, f(x), 2) for K, x in ((KA, A), (KB, B))); r = np.roots(b-a); r = r[np.isreal(r)].real; r = r[np.argmin(abs(r))]
    return r+.351, np.polyval(b, r), np.log2(np.polyval(np.polyder(b), r)/np.polyval(np.polyder(a), r))
if __name__ == '__main__':
    g = np.random.default_rng(0); rs = lambda D: D[g.integers(0, len(D), len(D))]
    for kind in ('lat', 'cont'):
        for nm, f in est.items():
            out = []
            for R in (8, 16, 32, 64, 128, 256):
                KA, A = load(kind, R); KB, B = load(kind, 2*R)
                if A is None or B is None: continue
                c = pair(KA, A, KB, B, f); e = np.std([pair(KA, rs(A), KB, rs(B), f) for _ in range(200)], 0); out.append((R, c[0], e[0]))
                print(f'{kind:5s}{nm:9s} {R:3d}-{2*R:3d} ({len(A)},{len(B)}): kappa {c[0]:.4f}({e[0]:.4f})  D {c[1]:.3f}({e[1]:.3f})  1/nu {c[2]:.3f}({e[2]:.3f})')
