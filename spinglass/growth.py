"""python growth.py rule seconds : exact <|dF|> at fixed T against R for any rule, spanning cells removed; every 10th sample solved upside down as a rounding check"""
import sys, time, numpy as np
from exact import *
rule, sec = sys.argv[1], float(sys.argv[2]); T = np.array([.5, 1., 2., 4., 8.]); err = []; out = []; np.seterr(all='ignore')
for R in (8, 16, 32):
    t0 = time.time(); X = []; k = -1
    while time.time()-t0 < sec*{8: .15, 16: .25, 32: .6}[R]:
        k += 1; G = Glass(R, R*10**6+k, 'af', rule)
        if (G.S.seam & (G.S.i == G.S.j)).any(): continue
        a = G.lnz(1, 1/T); b = G.lnz(-1, 1/T); d = G.st[1][0]-G.st[-1][0]; X.append(np.r_[d, d-T*(a-b)])
        if len(X) % 10 == 1: err.append(abs(mirror(G).lnz(1, 1/T)-a))
    X = abs(np.array(X)); out.append((R, len(X), X.mean(0), X.std(0)/len(X)**.5, np.median(X, 0)))
print('\n'+rule, ' T = 0', *T, '| rounding: worst by T', np.array(err).max(0).round(9))
for R, n, m, e, md in out: print(f'  R {R:3d} n {n:4d} mean '+' '.join(f'{a:7.3f}({b:.3f})' for a, b in zip(m, e))+' | median '+' '.join(f'{a:.3f}' for a in md))
