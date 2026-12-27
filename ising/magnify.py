"""Same random partitions (base l=8, 64 cells) magnified by g at fixed c=p*l, against their own superspin model."""
import numpy as np, sys
from model import *
c=.5; N=64; S=12; Ts=(1.3,1.5,1.6,1.8); g=int(sys.argv[1]); ns=int(sys.argv[2]); A=np.zeros((S,len(Ts),6))
for sd in range(S):
    lab=partition(64,N,'sr',sd)
    if g==0:                      # superspin limit
        i,j,w=contacts(lab); area=np.bincount(lab.ravel())
        for a,T in enumerate(Ts):
            # magnetisation weighted by domain area
            K=c*float(m1sq(T))/T*w/8; s=np.ones(N,np.int8); cc=np.arange(N,dtype=np.int32); v=[]
            for k in range(ns):
                sw(N,i,j,K,1.,cc,N,s,1,0,k+sd*10**6)
                v.append((area*s).sum()/area.sum())
            v=np.array(v)[ns//10:]; A[sd,a,2]=(v**2).mean(); A[sd,a,3]=(v**4).mean()
    else:
        lab=np.kron(lab,np.ones((g,g),np.int32)).astype(np.int32); L=64*g; I,J,W=bonds(lab); Jb=np.where(W,c/(8*g),1.); s=np.ones(L*L,np.int8)
        for a,T in enumerate(Ts): A[sd,a]=sw(L*L,I,J,Jb,1/T,lab.ravel(),N,s,ns//5,ns,sd*1000+a)
np.savez(f'results/magnify_g{g}.npz',T=Ts,A=A); m=A.mean(0); print(f'g={g} l={8*g}: U =',np.round(1-m[:,3]/3/m[:,2]**2,3),' per-sample mean U =',np.round((1-A[:,:,3]/3/A[:,:,2]**2).mean(0),3))
