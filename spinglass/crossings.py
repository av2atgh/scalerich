"""xi/R and Binder ratio against T by size, with bootstrap over samples, and crossing temperatures of successive sizes. Equilibration: change between the last two logarithmic time bins."""
import glob, sys, re, numpy as np
HI=len(sys.argv)>1 and sys.argv[1]=='high'   # 'high': the runs around the crossing (seeds >=5000)
def load(d,R,sg):
    Z=[np.load(f) for f in sorted(glob.glob(f'results/sg_d{d}_R{R}_{sg}_*.npz')) if (int(f.split('_')[-1][:-4])>=5000)==HI]; return (np.concatenate([z['O'] for z in Z]),Z[0]['T']) if Z else None
def obs(O,R):
    m=O.mean(0); return np.sqrt(np.maximum(m[:,0]/m[:,2]-1,1e-9))/(2*np.sin(np.pi/R))/R,.5*(3-m[:,1]/m[:,0]**2)
def cross(x,a,b):
    d=b-a; i=[k for k in range(len(d)-1) if d[k]>0>=d[k+1]]; return x[i[-1]]+d[i[-1]]/(d[i[-1]]-d[i[-1]+1])*(x[i[-1]+1]-x[i[-1]]) if i else np.nan
g=np.random.default_rng(0)
for d,sg,Rs in ((3,'af',(4,6,8,10,12)),(3,'random',(4,6,8,10,12)),(2,'af',(6,10,16))):
    D={R:load(d,R,sg) for R in Rs}; D={R:v for R,v in D.items() if v}; print(f'\nd={d} {sg}')
    for R,(O,T) in D.items():
        B=np.array([obs(O[g.integers(0,len(O),len(O)),-1],R) for _ in range(200)]); x,b=obs(O[:,-1],R); x2,b2=obs(O[:,-2],R); w=np.where(abs(x-x2)<.02*x)[0]; ok=T[w.min()] if len(w) else np.inf
        print(f' R={R} n={len(O)} equilibrated (2%) down to T~{ok:.2f}\n   T    ',*(f'{t:9.2f}' for t in T[::2]),'\n   xi/R ',*(f'{v:5.3f}({int(round(1e3*e)):02d})' for v,e in zip(x[::2],B[:,0].std(0)[::2])),'\n   g    ',*(f'{v:5.3f}({int(round(1e3*e)):02d})' for v,e in zip(b[::2],B[:,1].std(0)[::2])))
    K=list(D)
    for a,b in zip(K,K[1:]):
        (A,Ta),(C,Tc)=D[a],D[b]; u=np.linspace(np.log(max(Ta[0],Tc[0])),np.log(min(Ta[-1],Tc[-1])),400); r=[]
        for _ in range(300):
            p=obs(A[g.integers(0,len(A),len(A)),-1],a); q=obs(C[g.integers(0,len(C),len(C)),-1],b); r.append([np.exp(cross(u,np.interp(u,np.log(Ta),p[i]),np.interp(u,np.log(Tc),q[i]))) for i in (0,1)])
        r=np.array(r); print(f'  crossing {a}-{b}: xi/R T={np.nanmedian(r[:,0]):.2f} [{np.nanpercentile(r[:,0],16):.2f},{np.nanpercentile(r[:,0],84):.2f}] found {np.isfinite(r[:,0]).mean():.2f};  g T={np.nanmedian(r[:,1]):.2f} [{np.nanpercentile(r[:,1],16):.2f},{np.nanpercentile(r[:,1],84):.2f}] found {np.isfinite(r[:,1]).mean():.2f}')
