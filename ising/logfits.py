"""Logarithmic versus power-law fits at kappa_c for the contact graph (L/l >= 16)."""
from analyze import *
from scipy.optimize import curve_fit
D={R:load('side',R) for R in (8,16,32,64,128,256)}
F={R:[fits(*D[R],R,np.random.default_rng(r)) for r in range(100)] for R in D}; F0={R:fits(*D[R],R,None) for R in D}
R=np.array(list(D),float); k=R>=16; l=np.log(R[k])
for xc in (.3500,.3505,.3510,.3515,.3520):
    g=lambda f,r:np.array([np.exp(np.polyval(f[0][4],xc-f[1]))/r,np.polyval(f[0][6],xc-f[1])])
    v=np.array([g(F0[r],r) for r in D]); e=np.array([np.std([g(f,r) for f in F[r]],0) for r in D]); o=f'{xc}: '
    for n,c,f,p in (('slope log',0,lambda l,a,b:a*np.abs(1+b*l)**-.5,(1.4,.4)),('slope pow',0,lambda l,a,b:a*np.exp(-b*l),(1.2,.08)),('C lnln',1,lambda l,a,b,c:a+b*np.log(np.abs(1+c*l)),(0,.5,3)),('C ln',1,lambda l,a,b:a+b*l,(.5,.1)),('C sat',1,lambda l,a,b,y:a-b*np.exp(-y*l),(1.4,1.3,.3))):
        q,_=curve_fit(f,l,v[k,c],p,e[k,c],absolute_sigma=True,maxfev=50000); o+=f' {n} chi2={(((f(l,*q)-v[k,c])/e[k,c])**2).sum():.1f}/{k.sum()-len(p)} {np.round(q,3)};'
    print(o)
