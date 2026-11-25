"""Full side spectrum s=(p+q)/2, p,q in roots of 2E U^p=1 (including p=1), tested on the mean of D at a=120,200."""
import numpy as np, cmath, math
from scipy.special import loggamma
from scipy.optimize import least_squares
from theory import W, mode_root
def root(a,k):
    f=lambda s: loggamma(2*a)+loggamma(a+s)-loggamma(a)-loggamma(2*a+s)+math.log(2)+2j*math.pi*k
    s=1-(W*k)**2/(4*(2*a+1))*2.9/1+1j*W*k
    for _ in range(200):
        d=(f(s+1e-6)-f(s-1e-6))/2e-6; ds=f(s)/d; s-=ds
        if abs(ds)<1e-12: break
    return s
from sim import tree
import time
per=2*np.log(2)
for a in (120,200):
    r1,r2=root(a,1),root(a,2)
    print('a',a,'rho1',np.round(r1,4),'rho2',np.round(r2,4))
    m1=(1+r1)/2; m2=(1+r2)/2; m3=(r1+r1.conjugate())/2; m4=r1
    # operator check of the predicted mixed mode in the odd sector
    print('  operator odd root near (p+qbar)/2=%.4f:'%m3.real, np.round(mode_root(a,'odd',m3+1e-3,500)[0],4), ' 2nd harmonic',np.round(m2,4),np.round(mode_root(a,'odd',m2,500)[0],4))
    d=np.load('results/sim_a%g.npz'%a); lx=np.log(d['x']); sel=lx>3; l=lx[sel]; y=d['mean'][1][sel]; se=np.sqrt(d['var'][1][sel]/1500)
    for lab,fixed in (('leading only',[]),('with (p+q)/2 modes',[m3,m2,m4])):
        def cols(p):
            c=[np.ones_like(l)]
            for z in [p[0]+1j*p[1]]+fixed:
                e=np.exp(z.real*l); c.append(e*np.cos(z.imag*l)); 
                if abs(z.imag)>1e-6: c.append(e*np.sin(z.imag*l))
            return np.column_stack(c)
        def r(p):
            M=cols(p)/se[:,None];n=np.linalg.norm(M,axis=0);M=M/n;c=np.linalg.lstsq(M,y/se,rcond=None)[0];return M@c-y/se
        f=least_squares(r,[m1.real,m1.imag]); print('  D mean fit',lab,np.round(f.x,4),'pred',np.round([m1.real,m1.imag],4),'chi2/pt %.2f'%(f.fun**2).mean())
# longer runs a=200: local variance exponents per factor 4
t=time.time(); a=200; kmax=10; edges=np.arange(0,kmax*16+1)*per/16; x=np.exp(edges); rng=np.random.default_rng(5)
R=np.array([tree(rng,a,x[-1]*1.0000001,edges,2**.5) for _ in range(400)]); v=R.var(0,ddof=1)
for q,nm,pr in ((0,'N',2*root(a,1).real),(1,'D',1+root(a,1).real)):
    u=np.array([np.mean((v[q]/x)[k*16:(k+1)*16]) for k in range(kmax)]); print(nm,'local var exponents',np.round(1+np.diff(np.log(u))/per,3)[3:],'asymptote',round(pr,3),'%.0fs'%(time.time()-t))
