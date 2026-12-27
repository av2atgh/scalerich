"""Ising model on the domain contact graph, K_ij = kappa * l_ij / l. kappa_c from Binder crossings."""
import numpy as np, sys, json
from model import *
rule=sys.argv[1]; seeds=int(sys.argv[2]); l=32
ks=np.array([float(x) for x in sys.argv[3].split(',')]); out={}
for T in (64,256,1024):
    L=int(l*T**.5); A=np.zeros((seeds,len(ks),6))
    for sd in range(seeds):
        i,j,w=contacts(partition(L,T,rule,sd)); c=np.arange(T,dtype=np.int32); s=np.ones(T,np.int8)
        for a,k in enumerate(ks[::-1]): A[sd,len(ks)-1-a]=sw(T,i,j,w/l,k,c,T,s,200,3000,sd*100+a)
    m=A.mean(0); U=1-m[:,3]/3/m[:,2]**2
    b=np.array([ (lambda q:1-q[:,3]/3/q[:,2]**2)(A[np.random.default_rng(r).integers(0,seeds,seeds)].mean(0)) for r in range(200)]).std(0)
    out[T]=dict(U=U.tolist(),err=b.tolist(),m2=m[:,2].tolist()); print(rule,T,' '.join(f'{u:.3f}({1000*e:.0f})' for u,e in zip(U,b)),flush=True)
json.dump(dict(kappa=ks.tolist(),**{str(k):v for k,v in out.items()}),open(f'results/superspin_{rule}.json','w'))
