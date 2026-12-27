"""Threshold at L=1024 for the partition rules, delta=0"""
from bark_nd import *
from model import partition
from thr import cross
import json
L=1024; X=np.array([.8,.9,1.,1.1,1.2,1.3,1.4,1.5,1.7,2.]); o={}
for rule in ('side','sr','cell','angle'):
    Y=[]
    for sd in range(6):
        W=walls(partition(L,L*L//64,rule,sd)); h=np.random.default_rng(sd+99).normal(0,.3,L*L).astype(np.float32); Y.append([jumps(order(L,2,W,p*.3,h)[0],0,0,1).max()/L**2 for p in X])
    Y=np.array(Y); g=np.random.default_rng(0); B=[cross(X,Y[g.integers(0,6,6)].mean(0)) for _ in range(300)]; o[rule]=[float(cross(X,Y.mean(0))),float(np.nanstd(B))]; print(rule,np.round(Y.mean(0),2),'threshold %.2f(%.2f)'%tuple(o[rule]),flush=True)
json.dump(o,open('results/thr_rules.json','w'))
