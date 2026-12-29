"""Jumps at T=0 with a demagnetising field, d=2 (order, jumps, couple are imported by the run scripts).
Extremal order: always reverse the least stable spin; that order does not depend on an infinite-range demagnetising field, so one
sequence gives the avalanches for every demagnetising factor: external field needed = h_i(t) + kap*(spins reversed so far)."""
import numpy as np, numba as nb
from model import *
@nb.njit(cache=True)
def order(L,Jr,Jd,h):
    n=L*L; s=np.zeros(n,np.int8); f=np.empty(n); cap=5*n; hk=np.empty(cap,np.float32); hi=np.empty(cap,np.int32); m=0; req=np.empty(n,np.float32); seq=np.empty(n,np.int32); t=0
    for i in range(n):
        x=i//L; y=i%L; f[i]=(Jr[x,y]+Jr[x,(y-1)%L]+Jd[x,y]+Jd[(x-1)%L,y])-h[i]
    for z in range(n):
        hk[m]=f[z]; hi[m]=z; j=m; m+=1
        while j>0 and hk[(j-1)//2]>hk[j]:
            q=(j-1)//2; hk[q],hk[j]=hk[j],hk[q]; hi[q],hi[j]=hi[j],hi[q]; j=q
    while m>0:
        i=hi[0]; m-=1; hk[0]=hk[m]; hi[0]=hi[m]; j=0
        while True:
            c=2*j+1
            if c>=m: break
            if c+1<m and hk[c+1]<hk[c]: c+=1
            if hk[c]>=hk[j]: break
            hk[c],hk[j]=hk[j],hk[c]; hi[c],hi[j]=hi[j],hi[c]; j=c
        if s[i]: continue
        s[i]=1; req[t]=f[i]; seq[t]=i; t+=1; x=i//L; y=i%L
        for d in range(4):
            if d==0: j=x*L+(y+1)%L; J=Jr[x,y]
            elif d==1: j=x*L+(y-1)%L; J=Jr[x,(y-1)%L]
            elif d==2: j=((x+1)%L)*L+y; J=Jd[x,y]
            else: j=((x-1)%L)*L+y; J=Jd[(x-1)%L,y]
            if s[j]==0 and J>0:
                f[j]-=2*J; hk[m]=f[j]; hi[m]=j; c=m; m+=1
                while c>0 and hk[(c-1)//2]>hk[c]:
                    q=(c-1)//2; hk[q],hk[c]=hk[c],hk[q]; hi[q],hi[c]=hi[c],hi[q]; c=q
    return req,seq
def jumps(req,kap,lo=.25,hi=.75):
    """avalanche sizes that start with reversed fraction in [lo,hi]"""
    n=len(req); e=req.astype(float)+kap*np.arange(n); r=np.maximum.accumulate(e); st=np.r_[0,np.where(r[1:]>r[:-1]+1e-9)[0]+1]; S=np.diff(np.r_[st,n]); k=(st>=lo*n)&(st<=hi*n); return S[k]
def couple(lab,p):
    L=len(lab); I,J,W=bonds(lab); n=L*L; return np.where(W[n:],p,1.).reshape(L,L),np.where(W[:n],p,1.).reshape(L,L)
