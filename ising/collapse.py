"""Data collapse P(S,delta)=S^-tau f(S delta^Delta): fit of tau, Delta by minimal spread between rescaled curves; bootstrap over samples."""
import numpy as np, sys
from scipy.optimize import minimize
K=[3e-7,1e-6,3e-6,1e-5,3e-5]; a=64
def curves(z,ids,smin,ks):
    out=[]
    for k in ks:
        S=np.concatenate([z[f'{k:.0e}_{i}'] for i in ids])/a; b=np.geomspace(smin,2e4,int(8*np.log10(2e4/smin))); h,_=np.histogram(S,b); c=np.sqrt(b[1:]*b[:-1]); m=h>=8
        if m.sum()<4: continue
        out.append((k,np.log(c[m]),np.log((h/np.diff(b))[m]/(S>=.25).sum()),1/np.sqrt(h[m])))
    return out
def cost(q,C):
    t,D=q; X=[(l+D*np.log(k),p+t*l,e) for k,l,p,e in C]; s=n=0        # y = S^tau P, x = S delta^Delta
    for i,(x,y,e) in enumerate(X):
        for j,(u,v,f) in enumerate(X):
            if i==j: continue
            m=(x>=u.min())&(x<=u.max()); 
            if m.sum(): r=(y[m]-np.interp(x[m],u,v))**2/(e[m]**2+np.interp(x[m],u,f)**2); s+=r.sum(); n+=m.sum()
    return s/max(n,1) if n>20 else 1e3
def best(C): return min((minimize(cost,q0,args=(C,),method='Nelder-Mead',options=dict(xatol=1e-3,fatol=1e-3)) for q0 in ((1.1,.65),(1.3,.75))),key=lambda r:r.fun)
if __name__=='__main__':
    for tag in ('side_1.0_2048','side_1.0_1024','cell_1.0_2048','side_2.0_2048'):
        z=np.load(f'results/col_{tag}.npz'); ns=int(z['ns'])
        for smin,ks in ((1,K),(3,K),(10,K),(3,K[:4]),(3,K[1:]),(10,K[:4])):
            r=best(curves(z,range(ns),smin,ks)); B=np.array([best(curves(z,np.random.default_rng(b).integers(0,ns,ns),smin,ks)).x for b in range(20)]).std(0)
            print(f'{tag} S/a>={smin} deltas {ks[0]:.0e}-{ks[-1]:.0e}: tau={r.x[0]:.3f}({B[0]:.3f}) Delta={r.x[1]:.3f}({B[1]:.3f}) cost={r.fun:.2f}',flush=True)
        m=[(lambda S:np.mean(S**2.)/S.mean())(np.concatenate([z[f'{k:.0e}_{i}'] for i in range(ns)])/a) for k in K]; q=[np.concatenate([z[f'{k:.0e}_{i}'] for i in range(ns)]).mean()/a for k in K]
        print('   <S2>/<S>:',np.round(m,0),'local Delta',np.round(-np.diff(np.log(m))/np.diff(np.log(K)),2),' <S> local',np.round(-np.diff(np.log(q))/np.diff(np.log(K)),2))
