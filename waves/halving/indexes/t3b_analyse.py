"""R*-tree (third-party code): Var of N (leaf splits) and D (axis 0 minus axis 1) over 60 seeds vs n, against the longest-side model on the same range (200 groups of 60)."""
import numpy as np,json
def model(rng,c,nmax,n0,grid):
    h=(c+1)//2; w=np.array([1.]);hh=np.array([1.]);tb=np.array([float(n0)]);need=np.array([c+1-n0]);first=rng.random()<.5;ev=[];ax=[]
    tb=np.zeros(1);need=np.array([c+1])
    while len(w):
        A=w*hh;tc=tb+rng.gamma(need)/A;k=tc<=nmax;w,hh,tc=w[k],hh[k],tc[k]
        if not len(w):break
        v=np.where(w==hh,first,w>hh);ev.append(tc);ax.append(np.where(v,1,-1));r=np.where(rng.random(len(w))<.5,h,c+1-h);u=rng.beta(r,c+1-r)
        w,hh,tb,need=np.concatenate([np.where(v,w*u,w),np.where(v,w*(1-u),w)]),np.concatenate([np.where(v,hh,hh*u),np.where(v,hh,hh*(1-u))]),np.concatenate([tc,tc]),np.concatenate([c+1-r,c+1-(c+1-r)])
    ev=np.concatenate(ev);ax=np.concatenate(ax);o=np.argsort(ev);k=np.searchsorted(ev[o],grid,side='right');return k,np.r_[0,np.cumsum(ax[o])][k]
def expo(V,x): # V period-averaged over the last two windows of factor 4
    L=np.log(x/x[-1])/np.log(4); a=np.mean((V/x)[L>-1]); b=np.mean((V/x)[(L<=-1)&(L>-2)]); return 1+np.log(a/b)/np.log(4)
rng=np.random.default_rng(3)
for bl in (512,1536):
    d=json.load(open('out/t3b_%d.json'%bl));c=d['cap'];runs=d['runs'];nmax=min(r[-1][1] for r in runs);grid=np.geomspace(nmax/64,nmax,97);x=grid/c
    N=[];D=[]
    for r in runs:
        a=np.array(r);k=np.searchsorted(a[:,1],grid,side='right');N.append(k);D.append(np.r_[0,np.cumsum(1-2*a[:,0])][k])
    N=np.array(N,float);D=np.array(D,float);eN,eD=expo(N.var(0,ddof=1),x),expo(D.var(0,ddof=1),x)
    g=np.array([np.array(model(rng,c,nmax,int(.75*c),grid),float) for _ in range(3000)]); mN=[];mD=[];lv=[]
    for _ in range(300):
        i=rng.integers(0,3000,len(runs));mN.append(expo(g[i,0].var(0,ddof=1),x));mD.append(expo(g[i,1].var(0,ddof=1),x));lv.append(g[i,1].var(0,ddof=1)[-1]/x[-1])
    print('cap %d pages %.0f | N exp data %.2f, model %.2f [%.2f,%.2f] | D exp data %.2f, model %.2f [%.2f,%.2f] | Var D/x at end: data %.2f model %.2f [%.2f,%.2f]'%(c,N[:,-1].mean(),eN,np.median(mN),*np.percentile(mN,[2.5,97.5]),eD,np.median(mD),*np.percentile(mD,[2.5,97.5]),D.var(0,ddof=1)[-1]/x[-1],np.median(lv),*np.percentile(lv,[2.5,97.5])),flush=True)
    print('   Var D/x by factor-4 windows data',[round(float(np.mean((D.var(0,ddof=1)/x)[(np.log(x/x[-1])/np.log(4)<=-j)&(np.log(x/x[-1])/np.log(4)>-j-1)])),3) for j in (2,1,0)],' Var N/x',[round(float(np.mean((N.var(0,ddof=1)/x)[(np.log(x/x[-1])/np.log(4)<=-j)&(np.log(x/x[-1])/np.log(4)>-j-1)])),4) for j in (2,1,0)])
