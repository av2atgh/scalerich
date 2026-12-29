"""python treetm_spins.py R samples: exact D for the full spin model, l=8, p l=1 (T2=1.547(2) from the Monte Carlo)"""
import sys, numpy as np
from treetm import *
T = np.array([1.49, 1.52, 1.55, 1.58, 1.61])
if __name__ == '__main__':
    R, n = int(sys.argv[1]), int(sys.argv[2]); A = []
    for i in range(n):
        box, cut, wall = full(8*R, R*R, 10**6*R+i); sd, S, _ = contract(box, cut, np.where(wall, 1/8, 1.)[None]/T[:, None]); A.append(walls(sd, S)[:, :2])
    np.savez(f'results/tm_spins_{R}_0.npz', K=1/T, D=np.array(A))
