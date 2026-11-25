"""Local exponent of the fundamental (pi/ln2) of E[D], per factor-4 window, long runs; plus direct amplitude test of the conserved sum."""
import numpy as np
from sim import tree
from modes_root import root
per=2*np.log(2)
for a,kmax,n in ((120,10,300),(200,10,300)):
    edges=np.arange(0,kmax*16+1)*per/16;x=np.exp(edges);rng=np.random.default_rng(11)
    m=np.mean([tree(rng,a,x[-1]*1.0000001,edges,2**.5) for _ in range(n)],axis=0)
    r=root(a,1);sd=(1+r)/2; om=sd.imag
    y=m[1]/x**sd.real; H=np.array([np.mean(y[k*16:(k+1)*16]*np.exp(-1j*om*edges[k*16:(k+1)*16])) for k in range(kmax)])
    print(a,'pred Re',round(sd.real,4),'local Re:',np.round(sd.real+np.diff(np.log(abs(H)))/per,3),'Im drift',np.round(np.diff(np.unwrap(np.angle(H)))/per,3))
# conservation: E sum over leaves of w^p h at p=rho1 equals start value (a=45), independent of orientation rule
a=45;r=root(a,1);rng=np.random.default_rng(3);w0,h0=2**.25,2**-.25
for rule in ('long','coin'):
    vals=[]
    for _ in range(3000):
        w=np.array([w0]);h=np.array([h0]);tot=0
        while len(w):
            k=w*h*300<1; tot+=np.sum(w[k]**r*h[k]); w=w[~k];h=h[~k]
            if not len(w):break
            v=(w>=h) if rule=='long' else rng.random(len(w))<.5
            u=rng.beta(a,a,len(w));w,h=np.concatenate([np.where(v,w*u,w),np.where(v,w*(1-u),w)]),np.concatenate([np.where(v,h,h*u),np.where(v,h,h*(1-u))])
        vals.append(tot)
    vals=np.array(vals);print(rule,'E sum w^p h',np.round(vals.mean(),4),'+-',np.round(vals.std()/3000**.5,4),'start',np.round(w0**r*h0,4))
