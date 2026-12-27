"""exps.py d: tau, Delta from the shape-free collapse, and local slope below the cutoff, for every size and p/sigma in results/nd_*"""
import sys, glob, re, json
from collapse import *
from flow import ml
d=int(sys.argv[1]) if len(sys.argv)>1 else 2; A=sys.argv[2] if len(sys.argv)>2 else '64'; KK=[3e-7,1e-6,3e-6,1e-5,3e-5]
def gather(d,L,ps,A):
    z={}; n=0
    for f in sorted(glob.glob(f'results/nd_d{d}_L{L}_a{A}_{ps}_*.npz')):
        q=np.load(f)
        for s in q['seeds']:
            for k in KK: z[f'{k:.0e}_{n}']=q[f'{k:.0e}_{s}']*64/int(A)
            n+=1
    return z,n
if __name__=='__main__':
    o={}
    for f in sorted({re.match(rf'results/nd_d{d}_L(\d+)_a{A}_([\d.]+)_',f).groups() for f in glob.glob(f'results/nd_d{d}_L*_a{A}_*.npz')},key=lambda t:(float(t[1]),int(t[0]))):
        L,ps=int(f[0]),f[1]
        if L<(2048 if d==2 else 128) or float(ps)<(.8 if d==2 else .3): continue
        z,n=gather(d,L,ps,A); v=[]; N=L**d
        for sm,lo in ((3,0),(10,0),(3,1),(10,1)):
            ks=[k for k in KK[lo:] if k*N>=(3 if lo==0 else 10)]
            try: r=best(curves(z,range(n),sm,ks)); v.append([*r.x,r.fun])
            except Exception: pass
        v=np.array([q for q in v if q[2]<900])
        if not len(v): continue
        B=np.array([best(curves(z,np.random.default_rng(b).integers(0,n,n),3,[k for k in KK if k*N>=3])).x for b in range(10)]).std(0) if n>1 else np.zeros(2)
        m=v[:,:2].mean(0); e=np.sqrt(B**2+(np.ptp(v[:,:2],0)/2)**2)
        loc=[]
        for a,b in ((4,16),(16,64),(64,256)):
            x=np.concatenate([z[f'{k:.0e}_{i}'] for k in KK if b*k**.7<.008 and k*N>=3 for i in range(n)] or [np.zeros(0)])/64; x=x[(x>=a)&(x<b)]; loc.append((round(ml(x,a,b),2),len(x)))
        o[f'{L}_{ps}']=[*m,*e,n]; print(f'd={d} a={A} L={L} p/s={ps} n={n} tau={m[0]:.2f}({e[0]:.2f}) Delta={m[1]:.2f}({e[1]:.2f}) costs {v[:,2].round(1)} local {loc}',flush=True)
    json.dump({k:list(map(float,v)) for k,v in o.items()},open(f'results/exps_d{d}_a{A}.json','w'))
