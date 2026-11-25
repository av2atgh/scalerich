"""2D long-side cuts. (A) other split laws, threshold selection. (B) selection: lognormal threshold noise, area-weighted."""
import numpy as np, json, time, sys
from laws import beta as betaroot
per=2*np.log(2); KM=9; edges=np.arange(0,KM*16+1)*per/16; X=np.exp(edges); ph=np.array([1.,-1.])
def sampler(rng,law,s):
    if law=='beta': a=(1/(4*s*s)-1)/2; return lambda n:rng.beta(a,a,n)
    if law=='uniform': return lambda n:rng.uniform(.5-s*3**.5,.5+s*3**.5,n)
    if law=='normal': return lambda n:np.clip(rng.normal(.5,s,n),.01,.99)
def tree(rng,U,sel,tau):
    nb=len(edges);N=np.zeros(nb);D=np.zeros(nb);w=np.array([2**.25]);h=1/w;tb=np.zeros(1);xm=X[-1]*(1+1e-9)
    while len(w):
        A=w*h
        if sel=='threshold': tc=1/A
        elif sel=='lognormal': tc=np.maximum(tb,np.exp(tau*rng.standard_normal(len(w)))/A)
        else: tc=tb+rng.exponential(size=len(w))/A
        k=tc<=xm; w=w[k];h=h[k];tc=tc[k]; v=w>=h
        i=np.searchsorted(edges,np.log(tc)-1e-12); N+=np.bincount(i,minlength=nb)[:nb]; D+=np.bincount(i,weights=np.where(v,1.,-1.),minlength=nb)[:nb]
        u=U(len(w)); w,h,tb=np.concatenate([np.where(v,w*u,w),np.where(v,w*(1-u),w)]),np.concatenate([np.where(v,h,h*u),np.where(v,h,h*(1-u))]),np.concatenate([tc,tc])
    return np.cumsum(N),np.cumsum(D)
def run(law,s,sel,tau,n,seed):
    rng=np.random.default_rng(seed);U=sampler(rng,law,s);R=[tree(rng,U,sel,tau) for _ in range(n)]
    o={}
    for q,nm in ((0,'N'),(1,'D')):
        Y=np.array([r[q] for r in R]); win=lambda Y:np.array([np.mean((Y.var(0,ddof=1)/X)[k*16:(k+1)*16]) for k in range(KM)]); vw=win(Y)
        e=lambda vw:1+np.polyfit(np.arange(3)*per,np.log(vw[-3:]),1)[0]
        b=np.random.default_rng(0); o['exp'+nm]=e(vw);o['se'+nm]=float(np.std([e(win(Y[b.integers(0,n,n)])) for _ in range(40)])); o['v'+nm]=vw.tolist()
    return o
if __name__=='__main__':
    out={}
    jobs=[('A',l,s,'threshold',0,400) for l in ('uniform','normal') for s in (.035,.045,.055,.065,.08)]+[('A','beta',.055,'threshold',0,400)]
    jobs+=[('B','beta',s,'lognormal',t,400) for s in (.025,.055) for t in (.1,.2,.4)]+[('B','beta',s,'area',0,400) for s in (.0125,.025,.055)]
    for j,(g,l,s,sel,tau,n) in enumerate(jobs):
        t=time.time();o=run(l,s,sel,tau,n,j+1);b=betaroot(l,s)[1];o.update(law=l,s=s,sel=sel,tau=tau,predN=max(1,2*b),predD=max(1,1+b)); out['%s_%s_%g_%s_%g'%(g,l,s,sel,tau)]=o
        print(l,s,sel,tau,'N %.3f(%.3f) pred %.3f | D %.3f(%.3f) pred %.3f'%(o['expN'],o['seN'],o['predN'],o['expD'],o['seD'],o['predD']),'| last var/x N %.3f D %.3f'%(o['vN'][-1],o['vD'][-1]),'%.0fs'%(time.time()-t),flush=True)
        json.dump(out,open('results/sim.json','w'),indent=1)
