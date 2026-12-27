"""Matching = brute force over all spin states, for both boundary conditions; geometry checks."""
import sys, os, itertools, numpy as np
sys.path.insert(0,os.path.join(os.path.dirname(__file__),'..'))
from cells import *
n=0
for rule,sign,seed in itertools.product(('side','random'),('af','random'),range(60)):
    S=System(3.2,seed,rule,sign)
    if not 5<=S.n<=16: continue
    s=1-2*((np.arange(2**(S.n-1))[:,None]>>np.arange(S.n))&1); E=[]
    for tw in (1,-1):
        g=np.where(S.seam,tw,1)*S.sg; E.append(((s[:,S.i]*s[:,S.j]*g>0)*S.w).sum(1).min())
    M=sorted(x[0] for x in S.two()); assert np.allclose(M,sorted(E),atol=1e-6),(rule,sign,seed,M,E); n+=1
print('ground states = enumeration:',n,'systems PASS'); assert n>100
for seed in range(5):
    S=System(20,seed); b=S.box; assert abs(((b[:,1]-b[:,0])*(b[:,3]-b[:,2])).sum()-400)<1e-8
    assert abs(S.w[S.seam].sum()-20)<1e-9; per=2*((b[:,1]-b[:,0])+(b[:,3]-b[:,2])).sum()-40; assert abs(per/2-S.w.sum())<1e-8                       # every wall counted once, open top and bottom left out
    for t in (0,1): f=S.ground(t)[1]; q=np.bincount(np.r_[S.a[f],S.b[f]],minlength=S.m)%2; assert (q[2:]==S.par[2:]).all() and q[1]==t
print('area, wall length, junction parity PASS')
S=System(6,613441); a=np.sort(np.c_[S.a,S.b],1); print('sample 613441 (aborted the library before): closed walls',(a[:,0]==a[:,1]).sum(),'parallel walls',len(a)-len(np.unique(a,axis=0)),'dE',round(2*abs(S.two()[0][0]-S.two()[1][0]),3))
