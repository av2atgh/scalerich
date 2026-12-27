"""Zero-temperature single-flip quench from a random state."""
import numpy as np, numba as nb
from model import *
@nb.njit(cache=True)
def run(s,Jr,Jd,L,sweeps,seed):
    np.random.seed(seed)
    for t in range(sweeps*L*L):
        x=np.random.randint(L); y=np.random.randint(L)
        h=Jd[x,y]*s[(x+1)%L,y]+Jd[x-1,y]*s[x-1,y]+Jr[x,y]*s[x,(y+1)%L]+Jr[x,y-1]*s[x,y-1]
        d=h*s[x,y]
        if d<-1e-12 or (abs(d)<=1e-12 and np.random.random()<.5): s[x,y]=-s[x,y]
L=192; N=144
print('rule p | excess wall length per site | fraction of it on partition walls (walls/bonds) | q | |m|')
for rule in ('grid','sr'):
  for p in (1.,.95,.8,.5,.1):
    R=[]
    for sd in range(4):
        lab=partition(L,N,rule,sd); I,J,W=bonds(lab); n=L*L
        Jd=np.where(W[:n],p,1.).reshape(L,L); Jr=np.where(W[n:],p,1.).reshape(L,L)
        s=np.random.default_rng(sd).choice(np.array([-1,1],np.int8),(L,L)); run(s,Jr,Jd,L,4000,sd)
        u=s.ravel()[I]!=s.ravel()[J]; a=np.bincount(lab.ravel()); M=np.bincount(lab.ravel(),s.ravel())
        R.append([u.sum()/n,u[W].sum()/max(u.sum(),1),W.mean(),(M*M/a).sum()/n,abs(s.mean())])
    print(rule,p,np.round(np.mean(R,0),3),flush=True)
