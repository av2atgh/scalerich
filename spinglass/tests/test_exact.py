import sys, os, itertools, time; sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import numpy as np
from exact import *
T = np.array([.1, .14, .2, .5, 1., 3.]); bad = n = 0; worst = 0
for sign in ('af', 'random'):
    for seed in range(150):
        try: G = Glass(3, seed, sign)
        except (ValueError, IndexError, KeyError, RuntimeError) as e: print('skip', sign, seed, type(e), e); continue
        S = G.S
        if S.n > 14: continue
        s = np.array(list(itertools.product((1, -1), repeat=S.n)))
        for bc in (1, -1):
            E = (S.w*S.sg*np.where(S.seam, bc, 1)*s[:, S.i]*s[:, S.j]).sum(1); E0 = E.min(); assert abs(E0-G.st[bc][0]) < 1e-9
            ex = np.log(np.exp(-(E-E0)[:, None]/T).sum(0)/2); d = abs(G.lnz(bc, 1/T)-ex).max(); worst = max(worst, d); bad += d > 1e-8; n += 1
print('cases', n, 'failures', bad, 'worst', worst); assert bad == 0
for R in (16, 32, 64):
    t = time.time(); G = Glass(R, 5); T = np.array([.1, .2, .4, .8, 1.6]); a = G.lnz(1, 1/T).round(4); tt = time.time()-t; G.lnz(1, 10.); print('R', R, 'lnZ rel', a, 'largest entry at T=.1', f'{G.big:.1e}', round(tt, 2), 's')
