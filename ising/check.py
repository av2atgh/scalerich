import numpy as np, time
from scipy.special import ellipk
from model import *
# 1. exact energy, p = 1
for T in (2.0, TC0, 2.6):
    K=1/T; k=2*np.sinh(2*K)/np.cosh(2*K)**2
    ex=-1/np.tanh(2*K)*(1+2/np.pi*(2*np.tanh(2*K)**2-1)*(ellipk(min(k*k,1-1e-15)) if T!=TC0 else 0))
    lab=partition(128,64,'sr',1); I,J,W=bonds(lab); t=time.time()
    r=sw(128**2,I,J,np.ones(len(I)),K,lab.ravel(),64,np.ones(128**2,np.int8),500,5000,1)
    print(f'T={T:.4f} e={r[0]:.4f} Onsager={ex:.4f} U4={1-r[3]/3/r[2]**2:.4f} t={time.time()-t:.1f}s')
# 2. edge magnetisation formula vs strip of free edges (p=0 along one line)
L=128; lab=np.zeros((L,L),np.int32); I,J,W=bonds(lab); Jb=np.ones(len(I)); Jb[:L*L][W[:L*L]]=0
import numba as nb
for T in (1.6,2.0,2.15):
    s=np.ones(L*L,np.int8); acc=[]
    for k in range(4000):
        sw(L*L,I,J,Jb,1/T,lab.ravel(),1,s,1,0,k+1) if k>=200 else sw(L*L,I,J,Jb,1/T,lab.ravel(),1,s,1,0,k+1)
        g=s.reshape(L,L)
        if k>=200: acc.append(abs(g[0].mean()))
    print(f'T={T} edge m1 MC={np.mean(acc):.4f} exact={np.sqrt(m1sq(T)):.4f}')
# 3. partition statistics; every domain pattern is a strict single-flip minimum
for rule in ('grid','sr','cell'):
    lab=partition(256,256,rule,3); I,J,W=bonds(lab); a=np.bincount(lab.ravel()); i,j,l=contacts(lab)
    rng=np.random.default_rng(0); worst=9
    for _ in range(50):
        s=rng.choice([-1,1],256)[lab.ravel()]
        h=np.zeros(256**2); Jb=np.where(W,.99,1.); np.add.at(h,I,Jb*s[J]); np.add.at(h,J,Jb*s[I]); worst=min(worst,(h*s).min())
    print(rule,'cells',len(a),'wall frac',W.mean().round(4),'max area',a.max(),'<n>',2*len(i)/len(a),'sum l/(ℓT)',l.sum()/16/256,'min s*h at p=.99',worst.round(4))
