"""Specific heat of the full model, rule 'side', c=.5: cpeak.py l R samples sweeps"""
import sys
from fss import *
l,R,S,ns=map(int,sys.argv[1:]); Ts=np.array([1.5,1.7,1.9,2.0,2.05,2.1,2.15,2.2,2.25,2.3,2.4]); C=np.zeros((S,len(Ts)))
for sd in range(S):
    n,I,J,g,w,cs=full(R,l,.5/l,'side',sd); s=np.ones(n,np.int8)
    for a,T in enumerate(Ts): o=mc(n,I,J,g,1/T,w,cs,s,ns//5,ns,sd*100+a+1); C[sd,a]=(o[4]-o[3]**2)*n/T**2
np.savez(f'results/cpeak_l{l}_R{R}.npz',T=Ts,C=C); print('C',l,R,C.mean(0).round(3),flush=True)
