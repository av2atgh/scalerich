"""Collapse of xi/L and U: y=F(x), F cubic. x=(k-kc)R^(1/nu) [power] or (k-kc)R(1+B ln R)^(-1/2) [Ising+log]; joint fit, shared kc; bootstrap over partitions."""
import numpy as np, json
from scipy.optimize import least_squares
from analyze import load
from fss import observables
RS=(8,16,32,64,128,256); D={R:load('side',R) for R in RS}
def data(rng=None):
    o={}
    for R in RS:
        A,x=D[R]; n=A.shape[1]; i=np.arange(n) if rng is None else rng.integers(0,n,n); o[R]=np.array([observables(A[j][i],R)[:2] for j in range(len(x))])
    return o
E=np.std([[v for R in RS for v in q[R].ravel()] for q in (data(np.random.default_rng(s)) for s in range(100))],0); ER={}; k=0
for R in RS: n=len(D[R][1])*2; ER[R]=E[k:k+n].reshape(-1,2); k+=n
def X(R,x,kc,c,mode): return (x-kc)*(R**c if mode=='power' else R*(1+c*np.log(R))**-.5 if mode=='log' else R)
def fit(o,mode,rs,obs=(0,1)):
    def res(q):
        r=[]
        for j in obs:
            x=np.concatenate([X(R,D[R][1],q[0],q[1] if len(q)>1 else 0,mode) for R in rs]); y=np.concatenate([o[R][:,j] for R in rs]); e=np.concatenate([ER[R][:,j] for R in rs]); y=np.log(y) if j==1 else y; e=e/np.exp(y) if j==1 else e
            M=np.vander(x/2,4)/e[:,None]; r.append(M@np.linalg.lstsq(M,y/e,rcond=None)[0]-y/e)
        return np.concatenate(r)
    s=least_squares(res,[.3505]+([] if mode=='ising' else [.92 if mode=='power' else .5]),x_scale=[1e-3]+([] if mode=='ising' else [.1])); n=sum(len(D[R][1]) for R in rs)*len(obs); return s.x,2*s.cost,n-len(s.x)-4*len(obs)
if __name__=='__main__':
    o=data(); out={}
    for obs,nm in (((0,1),'both'),((1,),'xi/L'),((0,),'U')):
        for rs in (RS,RS[1:],RS[2:],RS[3:]):
            for mode in ('ising','power','log'):
                q,c,dof=fit(o,mode,rs,obs); 
                if dof<1: continue
                B=np.array([fit(data(np.random.default_rng(b)),mode,rs,obs)[0] for b in range(25)]).std(0) if obs==(0,1) else np.zeros(len(q)); out[f'{nm}_{mode}_{rs[0]}']=[q.tolist(),B.tolist(),c,dof]
                print(nm,mode,'R>=%d'%rs[0],'kc,c',q.round(4),'+-',B.round(4),'chi2/dof %.1f/%d'%(c,dof),flush=True)
    json.dump(out,open('results/fsscollapse.json','w'))
