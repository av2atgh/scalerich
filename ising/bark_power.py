"""Power-law regimes of the T=0 jumps.
Extremal order: always reverse the least stable spin; that order does not depend on an infinite-range demagnetising field, so one
sequence gives the avalanches for every demagnetising factor: external field needed = h_i(t) + kap*(spins reversed so far)."""
import numpy as np, numba as nb, json, sys, time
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
def tau(S,smin,smax):
    """maximum-likelihood exponent of S^-tau on [smin,smax] (continuous)"""
    from scipy.optimize import minimize_scalar
    x=S[(S>=smin)&(S<=smax)].astype(float); 
    if len(x)<30: return np.nan,np.nan,len(x)
    g=np.log(x).mean(); nll=lambda t: t*g+np.log((smax**(1-t)-smin**(1-t))/(1-t)); t=minimize_scalar(nll,bounds=(.2,4.001),method='bounded').x; h=1e-3; c=(nll(t+h)+nll(t-h)-2*nll(t))/h/h
    return t,1/np.sqrt(c*len(x)),len(x)
def couple(lab,p):
    L=len(lab); I,J,W=bonds(lab); n=L*L; return np.where(W[n:],p,1.).reshape(L,L),np.where(W[:n],p,1.).reshape(L,L)
def halted(L,q,seed,n0=64):
    """divide every live domain; each daughter is frozen with probability q; n0 domains to start. n(a) ~ a^-(2-2q)"""
    r=np.random.default_rng(seed); lab=partition(L,n0,'side',seed); st=[]; nxt=n0
    for c in range(n0): x,y=np.where(lab==c); st.append((x.min(),x.max()+1,y.min(),y.max()+1,c))
    while st:
        x0,x1,y0,y1,c=st.pop(); w,h=x1-x0,y1-y0; ax=0 if r.random()<w/(w+h) else 1
        if (w if ax==0 else h)<4: ax=1-ax
        if (w if ax==0 else h)<4: continue
        if ax==0: x=r.integers(x0+2,x1-1); B=[(x0,x,y0,y1,c),(x,x1,y0,y1,nxt)]; lab[x:x1,y0:y1]=nxt
        else: y=r.integers(y0+2,y1-1); B=[(x0,x1,y0,y,c),(x0,x1,y,y1,nxt)]; lab[x0:x1,y:y1]=nxt
        nxt+=1; st+= [b for b in B if r.random()>=q]
    return lab
if __name__=='__main__':
    sg=.3; L=1024; N=4096; mode=sys.argv[1]; t0=time.time()
    if mode=='demag':
        for ps in (0,.5,.7,1.,1.5,2.5):
            R=[]
            for sd in range(5): lab=partition(L,N,'side',sd); Jr,Jd=couple(lab,ps*sg); R.append(order(L,Jr,Jd,np.random.default_rng(sd+9).normal(0,sg,L*L))[0])
            np.save(f'results/big/req_p{ps}.npy',np.array(R))
            for kap in (0,1e-6,1e-5,1e-4):
                S=np.concatenate([jumps(r,kap) for r in R]); B=S[S>=16]
                print(f'p/s={ps} kap={kap:.0e}: n={len(B)} <S>={B.mean():.0f} max={B.max()} <S2>/<S>={np.mean(B**2.)/B.mean():.0f}  tau[256,2e3]=%.2f(%.2f) tau[2e3,2e4]=%.2f(%.2f) n=%d'%(*tau(S,256,2e3)[:2],*tau(S,2e3,2e4)),flush=True)
    else:
        for q in (.1,.25,.4):
            S=[];A=[]
            for sd in range(8): lab=halted(L,q,sd); Jr,Jd=couple(lab,0.); r,_=order(L,Jr,Jd,np.random.default_rng(sd).normal(0,.3,L*L)); S.append(jumps(r,0,0,1)); A.append(np.bincount(lab.ravel()))
            S=np.concatenate(S);A=np.concatenate(A); np.savez(f'results/halted_q{q}.npz',S=S,A=A)
            print(f'halted q={q}: predicted tau {2-2*q:.2f}; areas %.3f(%.3f) jumps %.3f(%.3f) on [100,3000], n=%d'%(*tau(A,100,3000)[:2],*tau(S,100,3000)),flush=True)
    print(round(time.time()-t0),'s')
