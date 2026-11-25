"""Bucket tree: a leaf holds up to 2t points; the (2t+1)-th arrival splits it at the median across the longest side of its box.
For points uniform in the box the mass fraction is Beta(t+1,t+1); each child starts with t points and splits after t+1 more arrivals:
split time = birth + Gamma(t+1)/mass (Poisson arrivals at unit rate per unit mass). N splits, D orientation sum; x = n/(t+1)."""
import numpy as np,json,time
from scipy.special import loggamma
import sys; sys.path.insert(0,'..')
from modes_root import root
def tree(rng,t,nmax,edges,s0):
    d=len(s0);nb=len(edges);ph=np.exp(2j*np.pi*np.arange(d)/d);N=np.zeros(nb);D=np.zeros(nb,complex)
    S=np.array([s0]);tb=np.zeros(1);need=np.array([2*t+1])
    while len(S):
        A=S.prod(1);tc=tb+rng.gamma(need)/A;k=tc<=nmax;S,tc=S[k],tc[k]
        if not len(S): break
        ax=S.argmax(1);i=np.searchsorted(edges,np.log(tc)-1e-12)
        N+=np.bincount(i,minlength=nb)[:nb];D+=np.bincount(i,weights=ph[ax].real,minlength=nb)[:nb]+1j*np.bincount(i,weights=ph[ax].imag,minlength=nb)[:nb]
        u=rng.beta(t+1,t+1,len(S));r=np.arange(len(S));a=S.copy();b=S.copy();a[r,ax]*=u;b[r,ax]*=1-u;S=np.concatenate([a,b]);tb=np.concatenate([tc,tc]);need=np.full(len(S),t+1)
    return np.cumsum(N),np.cumsum(D)
if __name__=='__main__':
    out={}
    for d,kmax,n in ((2,8,400),(3,5,400)):
        per=d*np.log(2)
        for t in (5,14,29,44,59,99,199):
            t0=time.time();lo=np.log(2*(t+1));edges=lo+np.arange(0,kmax*16+1)*per/16;x=np.exp(edges)/(t+1);rng=np.random.default_rng(t+d)
            s0=np.array([2**.25,2**-.25]) if d==2 else np.array([2**(1/3),1,2**(-1/3)])
            R=[tree(rng,t,np.exp(edges[-1])*(1+1e-9),edges,s0) for _ in range(n)];N=np.array([r[0] for r in R]);D=np.array([r[1] for r in R])
            vw=[np.array([np.mean((np.mean(abs(Y-Y.mean(0))**2,0)/x)[k*16:(k+1)*16]) for k in range(kmax)]) for Y in (N,D)]
            e=[1+np.polyfit(np.arange(3)*per,np.log(u[-3:]),1)[0] for u in vw]; ar=root(t+1,1).real if t>=9 else np.nan; sd=(ar+d-1)/d
            m=N.mean(0)/x; osc=np.ptp(m[-17:])/m[-17:].mean() if d==2 else np.nan
            md=abs(D.mean(0)); sdD=np.sqrt(np.mean(abs(D-D.mean(0))**2,0))
            print('d=%d t=%d capacity %d | N exp %.3f pred %.3f | D exp %.3f pred %.3f'%(d,t,2*t,e[0],np.nanmax([1,2*ar]),e[1],np.nanmax([1,2*sd])),'| splits %.0f, last-period relative oscillation of mean N %.4f, |E D|/sd %.2f'%(N[:,-1].mean(),osc,md[-17:].max()/sdD[-1]),'%.0fs'%(time.time()-t0),flush=True)
            out['%d_%d'%(d,t)]=dict(d=d,t=t,expN=e[0],expD=e[1],area=ar,side=sd,osc=osc,vN=vw[0].tolist(),vD=vw[1].tolist())
    json.dump(out,open('results/index.json','w'),indent=1)
