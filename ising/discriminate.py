"""Observables that separate the partition from scattered weak bonds. d L samples kind. Unseeded front, demagnetising field delta (absolute), two cycles with independent random fields on the same weak bonds.
small: share of jumps with S<a/4 (all sizes counted); wb: share of jump-boundary bonds that are weak (chance: density); rep: P(boundary in cycle 2 | boundary in cycle 1)/P(boundary in cycle 2); mode: <S^2>/<S> in domains"""
import sys,json
from null_walls import *
def lab_j(d,L,W,p,h,k):
    r,q=order(L,d,W,p,h); n=L**d; r=r.astype(float); e=r+k*np.arange(n); M=np.maximum.accumulate(e); new=np.r_[True,M[1:]>M[:-1]+1e-9]; j=np.cumsum(new)-1; o=np.empty(n,np.int64); o[q]=j; return o,np.bincount(j)
def bnd(o,L,d): a=o.reshape((L,)*d); return np.stack([(a!=np.roll(a,-1,k)).ravel() for k in range(d)])
if __name__=='__main__':
    d,L,ns=map(int,sys.argv[1:4]); kind=sys.argv[4]; out={}
    W0=walls(lab_(d,L,'side',0)); 
    for p,sg in ((0.,.3),(.09,.3),(.3,.3),(.6,.3),(.6,.2)):
        for k in ((1e-5,) if d==2 else (3e-5,)):
            R=[]
            for sd in range(ns):
                W=walls(lab_(d,L,'side',sd)); g=np.random.default_rng(sd+5000); V=W if kind=='side' else scatter(W,g) if kind=='scatter' else segment(W,L,g); B=[]
                for c_ in (0,1):
                    o,s=lab_j(d,L,V,p,np.random.default_rng(sd+99+1000*c_).normal(0,sg,L**d).astype(np.float32),k); B.append(bnd(o,L,d)); 
                    if c_==0: s0=s
                w=V.astype(bool); b1,b2=B; R.append([(s0<16).mean(),s0[s0<16].sum()/s0.sum(),w[b1].mean(),w.mean(),(b1&b2).sum()/b1.sum()/b2.mean(),(b1&b2).sum()/b1.sum(),(s0**2.).sum()/s0.sum()/64])
            m,e=np.mean(R,0),np.std(R,0)/ns**.5; out[f'{p}:{sg}']=[m.tolist(),e.tolist()]
            print(f'{kind:8s} d={d} p={p} s={sg}  small(count) {m[0]:.3f} small(area) {m[1]:.4f} | weak share of boundary {m[2]:.3f}({e[2]:.3f}) density {m[3]:.3f} | repeat: ratio {m[4]:.2f} prob {m[5]:.3f}({e[5]:.3f}) | size {m[6]:.2f}',flush=True)
    json.dump(out,open(f'results/discr_{kind}_d{d}_L{L}.json','w'))
