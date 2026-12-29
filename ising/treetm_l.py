"""python treetm_l.py l R samples: crossing data at other lattice spacings; also wall length per domain"""
import sys, numpy as np
from treetm import *
K = np.array([.335, .343, .351, .359, .367])
l, R, n = map(int, sys.argv[1:]); A = []; W = []
for i in range(n):
    box, cut = tree(R*l, R*R, 10**6*R+i); sd, S, _ = contract(box, cut, K/(l or 1)); A.append(walls(sd, S)[:, :2]); u = l or 1
    W.append(sum((b[3]-b[2] if c[0] == 0 else b[1]-b[0]) for b, c in zip(box, cut) if c)/(R*R*u))
np.savez(f'results/tml{l}_{R}.npz', K=K, D=np.array(A)); print(l, R, 'inner wall length per domain / l', np.mean(W), np.std(W)/n**.5)
