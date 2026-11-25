"""kappa = 1 - Re rho, omega = Im rho: leading complex root of 2E[U^s]=1, U ~ Beta(j, n-j), n=b+1 keys at split, j uniform on [ceil(m n), floor((1-m) n)] (Tree.splitMinNumber/splitMaxNumber; corrected 2026-11-25 from floor(m n), see PREREG) (j=n/2 for even split)."""
import numpy as np
from scipy.special import loggamma
def root(b,m=.5):
    n=b+1; j=np.array([n//2,n-n//2]) if m>=.5 else np.arange(int(np.ceil(n*m)),int(np.floor(n*(1.-m)))+1)
    W=2*np.pi/np.log(2)
    f=lambda s:2*np.mean(np.exp(loggamma(n)+loggamma(j+s)-loggamma(j)-loggamma(n+s)))-1
    v=.25/(n+1)+np.var(j/n); s=complex(1-8*np.pi**2*v/np.log(2)**3,W)
    for _ in range(200):
        d=(f(s+1e-6)-f(s-1e-6))/2e-6; st=f(s)/d; st*=min(1,.2/abs(st)); s-=st
        if abs(st)<1e-12: break
    return s if abs(f(s))<1e-8 else None
if __name__=='__main__':
    for b in (20,40,60,80,120,160,320,640):
        s=root(b);print('b',b,'kappa %.3f omega %.3f  59.3/(b+3)=%.3f'%(1-s.real,s.imag,59.3/(b+3)))
    for b in (160,320):
        for m in (.45,.4,.35,.3):
            s=root(b,m);print('URS b',b,'m',m,None if s is None else 'kappa %.3f omega %.3f'%(1-s.real,s.imag))
