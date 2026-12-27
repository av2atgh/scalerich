"""Barkhausen jumps, zero temperature: spins on a partition with a Gaussian random field (std sigma) and coupling p across walls,
field raised quasistatically from saturation (H_ext frozen during an avalanche). Jump size S = spins reversed at one H_ext.
barkhausen.py -> results/bark_T0.json"""
import numpy as np, numba as nb, json, sys, time
from model import *
@nb.njit(cache=True)
def sweep(L,Jr,Jd,h):
    """returns avalanche sizes, trigger fields, avalanche id of each spin, with all bonds >= 0 (abelian dynamics)"""
    n=L*L; s=-np.ones(n,np.int8); f=np.empty(n); av=np.zeros(n,np.int32)
    for i in range(n):
        x=i//L; y=i%L; f[i]=h[i]-(Jr[x,y]+Jr[x,(y-1)%L]+Jd[x,y]+Jd[(x-1)%L,y])
    # binary heap on -f with lazy updates
    cap=6*n; hk=np.empty(cap); hi=np.empty(cap,np.int32); m=0
    def _dummy(): return 0
    S=[]; H=[]; st=np.empty(n,np.int32); q=0; Hx=-1e9
    for i in range(n):
        hk[m]=-f[i]; hi[m]=i; j=m; m+=1
        while j>0 and hk[(j-1)//2]>hk[j]:
            p=(j-1)//2; hk[p],hk[j]=hk[j],hk[p]; hi[p],hi[j]=hi[j],hi[p]; j=p
    na=0
    while m>0:
        k=-hk[0]; i=hi[0]; m-=1; hk[0]=hk[m]; hi[0]=hi[m]; j=0
        while True:
            c=2*j+1
            if c>=m: break
            if c+1<m and hk[c+1]<hk[c]: c+=1
            if hk[c]>=hk[j]: break
            hk[c],hk[j]=hk[j],hk[c]; hi[c],hi[j]=hi[j],hi[c]; j=c
        if s[i]==1 or k<f[i]-1e-9: continue
        Hx=max(Hx,-f[i]); na+=1; size=0; st[0]=i; q=1; s[i]=1
        while q>0:
            q-=1; i=st[q]; size+=1; av[i]=na; x=i//L; y=i%L
            for d in range(4):
                if d==0: j=x*L+(y+1)%L; J=Jr[x,y]
                elif d==1: j=x*L+(y-1)%L; J=Jr[x,(y-1)%L]
                elif d==2: j=((x+1)%L)*L+y; J=Jd[x,y]
                else: j=((x-1)%L)*L+y; J=Jd[(x-1)%L,y]
                f[j]+=2*J
                if s[j]==-1:
                    if f[j]+Hx>=0: s[j]=1; st[q]=j; q+=1
                    else:
                        hk[m]=-f[j]; hi[m]=j; c=m; m+=1
                        while c>0 and hk[(c-1)//2]>hk[c]:
                            p=(c-1)//2; hk[p],hk[c]=hk[c],hk[p]; hi[p],hi[c]=hi[c],hi[p]; c=p
        S.append(size); H.append(Hx)
    return np.array(S),np.array(H),av
def sample(L,N,rule,p,sigma,seed):
    lab=partition(L,N,rule,seed); I,J,W=bonds(lab); n=L*L
    Jd=np.where(W[:n],p,1.).reshape(L,L); Jr=np.where(W[n:],p,1.).reshape(L,L)
    S,H,av=sweep(L,Jr,Jd,np.random.default_rng(seed+77).normal(0,sigma,n)); a=np.bincount(lab.ravel())
    # largest single-avalanche share of every domain; number of domains (>half reversed) per avalanche
    key=lab.ravel().astype(np.int64)*(av.max()+1)+av; k,c=np.unique(key,return_counts=True); d=k//(av.max()+1); v=k%(av.max()+1)
    share=np.zeros(len(a)); np.maximum.at(share,d,c/a[d]); big=c>a[d]/2; dom=np.bincount(v[big],minlength=av.max()+1)
    return S,H,a,share,dom[1:]
if __name__=='__main__':
    t=time.time(); L=512; N=256
    for rule in ('side','grid','cell'):
        for sigma in (.3,):
            for p in (0,.02,.05,.1,.15,.2,.3,.5,.8):
                R=[sample(L,N,rule,p,sigma,s) for s in range(6)]
                S=np.concatenate([r[0] for r in R]); a=np.concatenate([r[2] for r in R]); sh=np.concatenate([r[3] for r in R]); D=np.concatenate([r[4] for r in R]); J=S[D>0]
                print(f'{rule} s={sigma} p={p}: domain-reversing jumps {len(J)}/{len(a)} domains; median share {np.median(sh):.3f}; domains/jump mean {D[D>0].mean():.2f} max {D.max()}; <S>/<a> {J.mean()/a.mean():.2f} <S2>/<S>2 {np.mean(J**2.)/np.mean(J)**2:.2f} (areas {np.mean(a**2.)/a.mean()**2:.2f}); H 10-90% {np.percentile(np.concatenate([r[1][r[4]>0] for r in R]),[10,90]).round(2)}',flush=True)
    print(time.time()-t)
