"""Longest-side-cut boxes in d dimensions, Beta(a,a); D = sum over cuts of exp(2 pi i k/d), k = cut axis. N = number of cuts.
Period-averaged var/x per window (one window = one side-wave period, factor 2^d in x); exponent from the last 3 windows; bootstrap se."""
import numpy as np, json, time, sys
from modes_root import root
def tree(rng,a,xmax,edges,s0):
    nb=len(edges);d=len(s0);N=np.zeros(nb);D=np.zeros(nb,complex);ph=np.exp(2j*np.pi*np.arange(d)/d)
    S=np.array([s0])
    while len(S):
        A=S.prod(1);k=S.argmax(1);i=np.searchsorted(edges,-np.log(A)-1e-12)
        N+=np.bincount(i,minlength=nb+1)[:nb]
        D+=np.bincount(i,weights=ph[k].real,minlength=nb+1)[:nb]+1j*np.bincount(i,weights=ph[k].imag,minlength=nb+1)[:nb]
        u=rng.beta(a,a,len(S));r=np.arange(len(S));S1=S.copy();S2=S.copy();S1[r,k]*=u;S2[r,k]*=1-u
        S=np.concatenate([S1,S2]);S=S[S.prod(1)*xmax>=1]
    return np.cumsum(N),np.cumsum(D)
if __name__=='__main__':
    out={}
    for d,kmax,n in ((2,9,600),(3,6,600)):
        per=d*np.log(2);edges=np.arange(0,kmax*16+1)*per/16;x=np.exp(edges)
        s0=np.array([2**.25,2**-.25]) if d==2 else np.array([2**(1/3),1.,2**(-1/3)])
        for a in (10,20,30,45,59.55,90,120,200):
            t=time.time();rng=np.random.default_rng(int(a*10)+d)
            R=[tree(rng,a,x[-1]*1.0000001,edges,s0) for _ in range(n)];N=np.array([r[0] for r in R]);D=np.array([r[1] for r in R])
            ar=root(a,1).real;sd=(ar+d-1)/d
            def win(ix):
                o=[]
                for Y in (N[ix],D[ix]):
                    v=np.mean(abs(Y-Y.mean(0))**2,axis=0); o.append(np.array([np.mean((v/x)[k*16:(k+1)*16]) for k in range(kmax)]))
                return o
            def ex(w): return [1+np.polyfit(np.arange(3)*per,np.log(u[-3:]),1)[0] for u in w]
            w=win(np.arange(n));e=ex(w);b=np.array([ex(win(rng.integers(0,n,n))) for _ in range(60)]).std(0)
            o=dict(d=d,a=a,area=ar,side=sd,expN=e[0],seN=b[0],predN=max(1,2*ar),expD=e[1],seD=b[1],predD=max(1,2*sd),vN=w[0].tolist(),vD=w[1].tolist(),per=per)
            out['%d_%g'%(d,a)]=o
            print(d,a,'N %.3f(%.3f) pred %.3f | D %.3f(%.3f) pred %.3f'%(e[0],b[0],o['predN'],e[1],b[1],o['predD']),'%.0fs'%(time.time()-t),flush=True)
            json.dump(out,open('results/sim_d.json','w'),indent=1)
