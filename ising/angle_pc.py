"""Scale-rich rule: threshold in p of the largest jump (delta=0) for sigma = p/100 (vanishing), .1 and .2: angle_pc.py L samples"""
import sys, json
from bark_nd import *
from model import partition
from thr import cross
L,ns=map(int,sys.argv[1:3]); P=np.array([.28,.3,.32,.34,.36,.38,.4,.42,.44,.46,.5]); Y={k:[] for k in ('p/100','.1','.2')}
for s in range(ns):
    W=walls(partition(L,L*L//64,'angle',s)); g=np.random.default_rng(s+99).normal(0,1,L*L)
    for k in Y: Y[k].append([jumps(order(L,2,W,p,(g*(p/100 if k=='p/100' else float(k))).astype(np.float32))[0],0,0,1).max()/L**2 for p in P])
o={}
for k in Y:
    y=np.array(Y[k]); r=np.random.default_rng(0); B=[cross(P,y[r.integers(0,ns,ns)].mean(0)) for _ in range(200)]; o[k]=[float(cross(P,y.mean(0))),float(np.nanstd(B))]; print('L',L,'sigma',k,y.mean(0).round(3).tolist(),'threshold p=%.3f(%.3f)'%tuple(o[k]),flush=True)
json.dump(o,open(f'results/angle_pc_L{L}.json','w'))
