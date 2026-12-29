"""python ferro.py rule R seconds block : ferromagnetic walls (p>0) on the same partitions, exact D = (F_AP-F_P)/T on a grid of T = 1/kappa. Spanning cells removed. T_2 of the contact graph = crossing of D for successive R (side rule: kappa_c .348 known)."""
import sys, time, numpy as np
from exact import *
np.seterr(all='ignore'); T = np.array([2.4, 2.7, 3, 3.4, 4, 5, 7, 12, 24.])
if __name__ == '__main__':
    rule, R, sec, blk = sys.argv[1], int(sys.argv[2]), float(sys.argv[3]), int(sys.argv[4]); T = np.array([float(t) for t in sys.argv[5].split(',')]) if len(sys.argv) > 5 else T; t0 = time.time(); X = []; k = 0
    while time.time()-t0 < sec:
        G = Glass(R, R*10**6+10**5*blk+k, 'ferro', rule); k += 1
        if (G.S.seam & (G.S.i == G.S.j)).any(): continue
        X.append((G.st[-1][0]-G.st[1][0])/T-G.lnz(-1, 1/T)+G.lnz(1, 1/T))
    np.savez(f'results/ferro_{rule}_{R}_{blk}.npz', T=T, D=np.array(X)); X = np.array(X); print(rule, R, 'n', len(X), 'of', k, 'median', np.median(X, 0).round(3), 'mean', X.mean(0).round(3), 'min', X.min().round(6), flush=True)
