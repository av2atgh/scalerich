"""python theta.py rule sign block seconds R1,R2,.. : ground-state domain-wall energy for any partition rule.
A cell that spans the cylinder touches itself across the seam and carries a trivial energy of order its height: flagged (span) and analysed apart.
columns: dE, span, cells, total wall length, walls crossed"""
import sys, time, numpy as np
from cells import System
rule, sign, blk, sec = sys.argv[1], sys.argv[2], int(sys.argv[3]), float(sys.argv[4]); Rs = [int(r) for r in sys.argv[5].split(',')]; out = {}
for R in Rs:
    t = time.time(); X = []; k = 0
    while time.time()-t < sec/len(Rs):
        S = System(R, R*10**6+50000*blk+k, rule, sign); (A, f), (B, h) = S.two(); X.append((2*abs(A-B), (S.seam & (S.i == S.j)).any(), S.n, S.w.sum(), (f ^ h).sum())); k += 1
    out[str(R)] = np.array(X, float)
np.savez(f'results/theta_{rule}_{sign}_{blk}.npz', **out); print(rule, sign, blk, {R: len(v) for R, v in out.items()})
