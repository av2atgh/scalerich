"""Vanishing random field: seeded contact-only front in d=2,3 at fixed delta/sigma. limit_nd.py d L samples rule p:sigma,... -> results/limit_*.json"""
import sys, json, time
from bark_nd import *
import collapse as c
from flow import ml
K=[3e-7,1e-6,3e-6,1e-5,3e-5,1e-4]
@nb.njit(cache=True)
def seeded(L,d,W,p,h):
    n=L**d; A=n//L; st=np.array([L**(d-1-a) for a in range(d)]); s=np.zeros(n,np.bool_); tch=np.zeros(n,np.bool_); f=np.empty(n)
    for i in range(n):
        q=0.
        for a in range(d):
            x=(i//st[a])%L; j=i-st[a] if x>0 else i+(L-1)*st[a]; q+=(p if W[a,i] else 1.)+(p if W[a,j] else 1.)
        f[i]=-1e9 if i<A else q-h[i]+1e4
    H=np.argsort(f).astype(np.int32); P=np.empty(n,np.int32); req=np.empty(n); m=n
    for k in range(n): P[H[k]]=k
    for t in range(n):
        i=H[0]
        if t>=A and i//A>=L-1: return req[A:t]
        req[t]=f[i]; s[i]=True; m-=1; z=H[m]; k=0
        while True:
            c=2*k+1
            if c>=m: break
            if c+1<m and f[H[c+1]]<f[H[c]]: c+=1
            if f[H[c]]>=f[z]: break
            H[k]=H[c]; P[H[k]]=k; k=c
        H[k]=z; P[z]=k
        for a in range(d):
            x=(i//st[a])%L
            for g in range(2):
                if a==0 and ((g==0 and x==L-1) or (g==1 and x==0)): continue
                if g==0: j=i+st[a] if x<L-1 else i-(L-1)*st[a]; J=p if W[a,i] else 1.
                else: j=i-st[a] if x>0 else i+(L-1)*st[a]; J=p if W[a,j] else 1.
                if s[j]: continue
                f[j]-=2*J
                if not tch[j]: tch[j]=True; f[j]-=1e4
                k=P[j]
                while k>0 and f[H[(k-1)//2]]>f[j]: H[k]=H[(k-1)//2]; P[H[k]]=k; k=(k-1)//2
                H[k]=j; P[j]=k
    return req[A:]
def lab_(d,L,rule,sd):
    if rule=='grid': e=8 if d==2 else 4; g=np.indices((L,)*d)//e; return sum(g[i]*(L//e)**i for i in range(d))
    if rule=='angle': from model import partition; return partition(L,L*L//64,'angle',sd)
    return (part2 if d==2 else part3)(L,L**d//64,sd,2)
if __name__=='__main__':
    d,L,ns=map(int,sys.argv[1:4]); rule=sys.argv[4]; t0=time.time(); PS=[tuple(map(float,x.split(':'))) for x in sys.argv[5].split(',')]; Z=[{} for _ in PS]; F=[[] for _ in PS]
    for sd in range(ns):
        W=walls(lab_(d,L,rule,sd)); g=np.random.default_rng(sd+99).normal(0,1,L**d)
        for (p,sg),z,fl in zip(PS,Z,F):
            r=seeded(L,d,W,p,g*sg); fl.append(len(r)/L**d); n=len(r)
            for k in K:
                e=r/sg+k*np.arange(n); M=np.maximum.accumulate(e); st=np.r_[0,np.where(M[1:]>M[:-1]+1e-12)[0]+1]; q=np.diff(np.r_[st,n]); z[f'{k:.0e}_{sd}']=q[(st>.2*n)&(st<.8*n)&(q>=16)]
    c.K=K; out={}
    for (p,sg),z,fl in zip(PS,Z,F):
        o=[]
        for sm,ks in ((3,K[1:]),(10,K[1:]),(3,K[:-1]),(10,K[:-1])):
            try: b=c.best(c.curves(z,range(ns),sm,ks)); o.append([*b.x,b.fun])
            except Exception: pass
        o=np.array([x for x in o if x[2]<900] or [[np.nan]*3]); al=[np.concatenate([z[f'{k:.0e}_{i}'] for i in range(ns)])/64 for k in K]; m=[np.mean(s**2)/s.mean() if len(s) else 0 for s in al]
        B=np.array([c.best(c.curves(z,np.random.default_rng(b).integers(0,ns,ns),3,K[1:])).x for b in range(8)]).std(0) if np.isfinite(o).all() else [np.nan]*2
        e=[np.hypot(np.ptp(o[:,i])/2,B[i]) for i in (0,1)]; pool=np.concatenate(al[1:4]); sl=[round(float(ml(pool[(pool>=l)&(pool<4*l)],l,4*l)),2) for l in (1,4,16)]
        out[f'{p}:{sg}']=[float(o[:,0].mean()),float(o[:,1].mean()),float(e[0]),float(e[1])]
        print(rule,f'd={d} L={L} p={p} p/s={p/sg:.3g}','tau %.2f(%.2f) Delta %.2f(%.2f)'%(o[:,0].mean(),e[0],o[:,1].mean(),e[1]),'cost',o[:,2].round(1),'<S2>/<S>',np.round(m).astype(int).tolist(),'slopes',sl,'filled %.2f'%np.mean(fl),round(time.time()-t0),'s',flush=True)
    import os
    f=f'results/limit_{rule}_d{d}_L{L}.json'; old=json.load(open(f)) if os.path.exists(f) else {}; json.dump({**old,**out},open(f,'w'))   # merge, keep earlier (p,sigma)
