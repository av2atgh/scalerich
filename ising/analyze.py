"""Quotient method on results/ss_*: crossings of xi/L and U between R and 2R, exponents at the crossing, bootstrap errors."""
import numpy as np, sys, json, os
from fss import observables
def fits(A,x,R,rng):
    n=A.shape[1]; A=A[:,rng.integers(0,n,n)] if rng is not None else A
    o=np.array([observables(A[a],R) for a in range(len(x))]); N=R*R
    Y=np.c_[o[:,0],o[:,1],np.log(o[:,2]),np.log(o[:,3]*N),np.log(o[:,4]*N),np.log(o[:,5]*N),o[:,6]*N*x**2]
    return [np.polyfit(x-x.mean(),Y[:,k],min(2,len(x)-1)) for k in range(7)],x.mean()
def cross(f1,f2,k):
    (p,a),(q,b)=f1,f2; g=np.linspace(a*.95,a*1.05,4001); d=np.polyval(p[k],g-a)-np.polyval(q[k],g-b)
    s=np.where(np.diff(np.sign(d))!=0)[0]
    if len(s)==0: return np.nan
    j=s[np.argmin(abs(g[s]-b))]; return g[j]+d[j]/(d[j]-d[j+1])*(g[j+1]-g[j])
def quot(f1,f2,k):
    x=cross(f1,f2,k); v=lambda f,m:np.polyval(f[0][m],x-f[1])
    return np.array([x,v(f1,0),v(f1,1),2+(v(f1,2)-v(f2,2))/np.log(2)-2,(v(f2,3)-v(f1,3))/np.log(2),(v(f2,4)-v(f1,4))/np.log(2),(v(f2,5)-v(f1,5))/np.log(2)])
if __name__=='__main__':
    out={}
    for kind in sys.argv[1:] or ('side','rbim'):
        D={}
        for R in (8,16,32,64,128,256):
            fs=[f'results/ss{t}_{kind}_{R}.npz' for t in ('','x')]; fs=[np.load(f) for f in fs if os.path.exists(f)]
            if fs: D[R]=(np.concatenate([z['A'] for z in fs],1),fs[0]['x'])
        Rs=sorted(D)
        for k,name in ((1,'xi/L'),(0,'U')):
            print(f'{kind}, crossings of {name}:  x*  U  xi/L  eta  1/nu(U) 1/nu(xi) 1/nu(chi)')
            for R in Rs[:-1]:
                c=quot(fits(*D[R],R,None),fits(*D[2*R],2*R,None),k)
                B=np.array([quot(fits(*D[R],R,np.random.default_rng(r)),fits(*D[2*R],2*R,np.random.default_rng(r+999)),k) for r in range(200)])
                e=np.nanstd(B,0); out[f'{kind}_{name}_{R}']=[c.tolist(),e.tolist()]
                print(f'  {R:3d}/{2*R:<3d}',' '.join(f'{a:.4f}({b:.4f})' for a,b in zip(c,e)),flush=True)
        for R in Rs:
            f=fits(*D[R],R,None); xc={'side':.3503,'rbim':.5195}[kind]; print(f'   R={R}: C at x_c = {np.polyval(f[0][6],xc-f[1]):.4f}')
    json.dump(out,open('results/quotients.json','w'))
