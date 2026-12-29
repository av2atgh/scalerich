"""python tests/test_treetm.py"""
import sys, os, time, itertools; sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import numpy as np
from treetm import *
from model import partition
def labels(L, box, cut):
    lab = np.zeros((L, L), int); n = 0
    for b, c in zip(box, cut):
        if c is None: lab[b[0]:b[1], b[2]:b[3]] = n; n += 1
    return lab, n
def brute(lab, n, g):
    """g(i,j axis arrays) = coupling of each lattice bond; free box; sum over all states of n cells"""
    s = np.array(list(itertools.product((1, -1), repeat=n)), float); E = np.zeros(len(s)); L = len(lab)
    J = np.zeros((n, n))
    for a, b, w in ((lab[:-1], lab[1:], g[0]), (lab[:, :-1], lab[:, 1:], g[1])): np.add.at(J, (a.ravel(), b.ravel()), w.ravel())
    np.fill_diagonal(J, 0); E = np.einsum('ki,ij,kj->k', s, J, s)-J.sum(); w = np.exp(E); out = []
    for A, B in ((lab[0], lab[-1]), (lab[:, 0], lab[:, -1])):
        p = (s[:, A] == 1).all(1); out.append(np.log(w[p & (s[:, B] == 1).all(1)].sum()/w[p & (s[:, B] == -1).all(1)].sum()) if not set(A) & set(B) else np.inf)
    return out+[np.log(w.sum()/2)]
bad = 0; nt = 0; inf = 0
for seed in range(300):
    N = 3+seed % 12; L = 12; box, cut = tree(L, N, seed); lab, n = labels(L, box, cut); k = np.array([.02, .1, .3])
    ref = partition(L, N, 'side', seed, wmin=1); same = len(set(zip(lab.ravel(), ref.ravel()))) == N; bad += not same
    sd, S, lz = contract(box, cut, k); w = walls(sd, S)
    for t in range(3):
        g = [np.full((L-1, L), k[t]), np.full((L, L-1), k[t])]; b = brute(lab, n, g); nt += 1
        for d in (0, 1):
            if np.isinf(b[d]): inf += 1; bad += w[t, d] < 15
            else: bad += abs(w[t, d]-b[d]) > 1e-8*max(1, np.exp(b[d]))
        bad += abs(lz[t]+w[t, 2]-b[2]) > 1e-9
print('contact graph vs enumeration, same partition as model.py:', nt, 'cases,', inf, 'directions with one cell on both edges, failures', bad); assert bad == 0
bad = 0
for seed in range(20):
    L = 4; box, cut, wall = full(L, 4, seed, 1); lab, n = labels(L, box, cut); tr, _ = tree(L, 4, seed, 1), 0; cell, _ = labels(L, *tr)
    K, p = .5, .3; kk = np.where(wall, p*K, K)[None]; sd, S, lz = contract(box, cut, kk); w = walls(sd, S)[0]
    b = brute(lab, n, [np.where(cell[:-1] != cell[1:], p*K, K), np.where(cell[:, :-1] != cell[:, 1:], p*K, K)]); bad += np.abs(np.r_[w[:2]-b[:2], lz[0]+w[2]-b[2]]).max() > 1e-9
print('all spins, p=.3, 4x4 vs enumeration: failures', bad); assert bad == 0
# Onsager: bulk free energy from sizes n,2n (removes edge term): f = [F(4n)-2*2*F(2n)... ] second difference in n of a n^2 + b n + c
K = np.array([.3, 1/TC0, .6]); F = {}
for n in (32, 64, 96):
    sd, S, lz = contract(*grid(n), K); F[n] = lz+walls(sd, S)[:, 2]+np.log(2)+2*n*(n-1)*K
f = (F[96]-2*F[64]+F[32])/(2*32**2); th = (np.arange(200000)+.5)*np.pi/200000
q = 2*np.sinh(2*K)/np.cosh(2*K)**2; ex = np.array([np.log(2*np.cosh(2*k))+np.log((1+np.sqrt(np.maximum(1-(a*np.sin(th))**2, 0)))/2).mean()/2 for k, a in zip(K, q)])
print('Onsager: difference of ln Z per site at K = .3, K_c, .6:', f-ex)
assert abs(f-ex)[[0, 2]].max() < 1e-6 and abs(f-ex)[1] < 3e-4
for a, b in ((16, 32), (32, 64), (64, 128)):
    k = 1/TC0+np.linspace(-.01, .01, 9); D = [walls(*contract(*grid(n), k)[:2])[:, 0] for n in (a, b)]; d = D[1]-D[0]; c = np.interp(0, d, k); print(f'square lattice crossing {a}-{b}: {c:.6f} (exact {1/TC0:.6f}), D there {np.interp(c, k, D[1]):.4f}')
assert abs(c-1/TC0) < 2e-4
for R in (32, 64, 128): box, cut = tree(0, R*R, 1); t0 = time.time(); r = contract(box, cut, np.array([.35, .36])); t1 = time.time(); walls(*r[:2]); print('R', R, 'ends', r[1].shape[1], f'{t1-t0:.1f}s + {time.time()-t1:.1f}s for 2 couplings')
