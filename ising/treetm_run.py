"""python treetm_run.py lat|cont R samples [first seed]: exact D=ln Z++/Z+- on the contact graph; lat = the lattice partitions of the Monte Carlo (16 sites per mean side)"""
import sys, numpy as np
from multiprocessing import Pool
from treetm import *
def coup(kind, R): return np.array([.335, .343, .351, .359, .367]) if R < 256 else np.array([-.004, 0, .004])+(.351 if kind == 'lat' else .347)
def one(a):
    kind, R, s = a; l = 16 if kind == 'lat' else 0; box, cut = tree(R*l, R*R, s); sd, S, _ = contract(box, cut, coup(kind, R)/(l or 1)); return walls(sd, S)[:, :2]
if __name__ == '__main__':
    kind, R, n = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]); s0 = int(sys.argv[4]) if len(sys.argv) > 4 else 0
    with Pool(3) as P: A = np.array(P.map(one, [(kind, R, 10**6*R+s0+i) for i in range(n)], chunksize=1))
    np.savez(f'results/tm_{kind}_{R}_{s0}.npz', K=coup(kind, R), D=A)
