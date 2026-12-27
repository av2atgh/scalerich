"""Null models for the vanishing-field limit: same number of weak bonds, structure removed.
'scatter': weak bonds of each direction at random positions; 'segment' (2D): maximal straight wall runs moved to random positions, topped up to the same number.
null_walls.py d L samples kind p:sigma,... -> results/null_{kind}_d{d}_L{L}.json"""
import sys,json,time,os
from limit_nd import *
def scatter(W,rng): return np.stack([rng.permutation(w) for w in W])
def segment(W,L,rng):
    out=[]
    for a in range(2):
        M=W[a].reshape(L,L).astype(bool); M=M if a==0 else M.T          # bonds along axis a; wall runs along the other axis = rows here
        N=np.zeros((L,L),bool); need=M.sum(); runs=[]
        for x in np.where(M.any(1))[0]:
            e=np.diff(np.r_[0,M[x].astype(int),0]); runs+=list(np.where(e<0)[0]-np.where(e>0)[0])
        runs=np.array(runs); have=0; q=list(rng.permutation(runs))
        while have<need:
            r=q.pop() if q else rng.choice(runs); x=rng.integers(L); y=(rng.integers(L)+np.arange(min(r,need-have)))%L; have+=(~N[x,y]).sum(); N[x,y]=True
        out.append((N if a==0 else N.T).ravel())
    return np.stack(out).astype(W.dtype)
if __name__=='__main__':
    d,L,ns=map(int,sys.argv[1:4]); kind=sys.argv[4]; PS=[tuple(map(float,x.split(':'))) for x in sys.argv[5].split(',')]; c.K=K; t0=time.time(); Z=[{} for _ in PS]; F=[[] for _ in PS]; A=[{k:[] for k in K} for _ in PS]
    for sd in range(ns):
        W=walls(lab_(d,L,'side',sd)); r_=np.random.default_rng(sd+5000); V=W if kind=='side' else scatter(W,r_) if kind=='scatter' else segment(W,L,r_); assert (V.sum(1)==W.sum(1)).all()
        g=np.random.default_rng(sd+99).normal(0,1,L**d)
        for (p,sg),z,fl,al in zip(PS,Z,F,A):
            r=seeded(L,d,V,p,g*sg); n=len(r); fl.append(n/L**d)
            for k in K:
                e=r/sg+k*np.arange(n); M=np.maximum.accumulate(e); st=np.r_[0,np.where(M[1:]>M[:-1]+1e-12)[0]+1]; q=np.diff(np.r_[st,n]); q=q[(st>.2*n)&(st<.8*n)]; al[k].append(q); z[f'{k:.0e}_{sd}']=q[q>=16]
    f=f'results/null_{kind}_d{d}_L{L}.json'; out=json.load(open(f)) if os.path.exists(f) else {}
    for (p,sg),z,fl,al in zip(PS,Z,F,A):
        o=[]
        for sm,ks in ((3,K[1:]),(10,K[1:]),(3,K[:-1]),(10,K[:-1])):
            try: b=c.best(c.curves(z,range(ns),sm,ks)); o.append([*b.x,b.fun])
            except Exception: pass
        o=np.array([x for x in o if x[2]<900] or [[np.nan]*3]); q={k:np.concatenate(al[k]) for k in K}
        m=[float((q[k]**2.).sum()/q[k].sum()/64) if len(q[k]) else 0 for k in K]; pool=np.concatenate([q[k] for k in K[1:4]])/64
        sl=[round(float(ml(pool[(pool>=l)&(pool<4*l)],l,4*l)),2) if ((pool>=l)&(pool<4*l)).sum()>30 else None for l in (.0625,.25,1,4,16,64)]
        B=np.array([c.best(c.curves(z,np.random.default_rng(b).integers(0,ns,ns),3,K[1:])).x for b in range(6)]).std(0) if np.isfinite(o).all() else [np.nan]*2
        e=[float(np.hypot(np.ptp(o[:,i])/2,B[i])) for i in (0,1)]; out[f'{p}:{sg}']=dict(tau=float(o[:,0].mean()),dtau=e[0],Delta=float(o[:,1].mean()),dDelta=e[1],cost=o[:,2].tolist(),m=m,n=[len(q[k]) for k in K],slopes=sl,filled=float(np.mean(fl)))
        print(f'{kind} d={d} L={L} p={p} p/s={p/sg:.3g} tau {o[:,0].mean():.2f}({e[0]:.2f}) Delta {o[:,1].mean():.2f}({e[1]:.2f}) cost',o[:,2].round(1),'<S2>/<S>',np.round(m,1).tolist(),'njumps',[len(q[k]) for k in K],'slopes',sl,'filled %.2f'%np.mean(fl),round(time.time()-t0),'s',flush=True)
    json.dump(out,open(f,'w'))
