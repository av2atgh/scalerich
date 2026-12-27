"""Collapse exponents for seeded-front jumps at fixed p,sigma in units delta/sigma: limit_fit.py L samples p:sigma"""
import sys
from limit import seeded
from bark_nd import *
import collapse as c
c.K=[3e-7,1e-6,3e-6,1e-5,3e-5,1e-4]
L,ns=map(int,sys.argv[1:3])
for ps in sys.argv[3].split(','):
    p,sg=map(float,ps.split(':')); z={}
    for sd in range(ns):
        r=seeded(L,walls(part2(L,L*L//64,sd,2)),p,np.random.default_rng(sd+99).normal(0,1,L*L)*sg)[L:]
        for k in c.K:
            e=r/sg+k*np.arange(len(r)); M=np.maximum.accumulate(e); st=np.r_[0,np.where(M[1:]>M[:-1]+1e-12)[0]+1]; q=np.diff(np.r_[st,len(r)]); z[f'{k:.0e}_{sd}']=q[(st>.2*len(r))&(st<.8*len(r))&(q>=16)]
    o=[]
    for sm,ks in ((3,c.K[1:]),(10,c.K[1:]),(3,c.K[:-1]),(10,c.K[:-1])):
        try: b=c.best(c.curves(z,range(ns),sm,ks)); o.append([*b.x,b.fun])
        except Exception as x: pass
    o=np.array(o); al=[np.concatenate([z[f'{k:.0e}_{i}'] for i in range(ns)])/64 for k in c.K]; m=[np.mean(s**2)/s.mean() for s in al]
    print('p',p,'sigma',sg,'p/sigma %.2f'%(p/sg),'tau %.2f+-%.2f Delta %.2f+-%.2f'%(o[:,0].mean(),np.ptp(o[:,0])/2,o[:,1].mean(),np.ptp(o[:,1])/2),'cost',o[:,2].round(1),'<S2>/<S>',np.round(m).astype(int).tolist(),'local Delta',np.round(-np.diff(np.log(m))/np.diff(np.log(c.K)),2).tolist(),flush=True)
