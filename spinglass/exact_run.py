"""python exact_run.py sign first R:samples ... : dF(T) per sample; same partitions as stiffness.py (seed R*10^5+k)"""
import sys, numpy as np
from multiprocessing import Pool
from exact import Glass
T = .12*2**(.5*np.arange(9))
def one(a): r, d = Glass(*a).dF(T); return np.r_[d, r]
if __name__ == '__main__':
    sign, k0 = sys.argv[1], int(sys.argv[2])
    with Pool(3) as P:
        for a in sys.argv[3:]:
            R, n = map(int, a.split(':')); X = np.array(P.map(one, [(R, R*10**5+k0+k, sign) for k in range(n)], chunksize=1)); np.savez(f'results/exact_{sign}_{R}_{k0}.npz', T=np.r_[0, T], dF=X); print(sign, R, n, 'rms dF', np.sqrt((X**2).mean(0)).round(3), flush=True)
