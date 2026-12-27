"""Would the boundary test work on a 32x32 annealer lattice? Open edges, random fields multiplicative (all local fields share one global gain): site i feels H(1+e_i).
T=0 single-flip dynamics; snapshots of independent instances at the field step closest to a reversed fraction 1/2; statistic: weak share of the up/down boundary."""
import numpy as np, numba as nb, json
from model import partition
@nb.njit(cache=True)
def sweep(L,Jr,Jd,e,dH):
    s=-np.ones((L,L)); out=np.zeros((L,L)); best=1.; H=0.; bm=0.
    while True:
        H+=dH; ch=True
        while ch:
            ch=False
            for x in range(L):
                for y in range(L):
                    if s[x,y]>0: continue
                    f=0.
                    if y<L-1: f+=Jr[x,y]*s[x,y+1]
                    if y>0: f+=Jr[x,y-1]*s[x,y-1]
                    if x<L-1: f+=Jd[x,y]*s[x+1,y]
                    if x>0: f+=Jd[x-1,y]*s[x-1,y]
                    if f+H*(1+e[x,y])>0: s[x,y]=1; ch=True
        m=(s>0).mean()
        if m>0.1 and m<0.9 and abs(m-.5)<best: best=abs(m-.5); out[:]=s; bm=m
        if m==1: return out,bm
def run(L,N,p,sg,kind,seed):
    lab=partition(L,N,'side',seed,wmin=2); a=lab[:,:-1]!=lab[:,1:]; b=lab[:-1]!=lab[1:]; g=np.random.default_rng(seed+7)
    if kind=='scatter': v=g.permutation(np.r_[a.ravel(),b.ravel()]); a,b=v[:a.size].reshape(a.shape),v[a.size:].reshape(b.shape)
    Jr=np.where(a,p,1.);Jd=np.where(b,p,1.); e=g.normal(0,sg/(2+2*p),(L,L)); s,m=sweep(L,Jr,Jd,e,.02)
    if m==0: return None
    u,v=s[:,:-1]!=s[:,1:],s[:-1]!=s[1:]; return ((u&a).sum()+(v&b).sum())/(u.sum()+v.sum()),(a.sum()+b.sum())/(a.size+b.size),m
out={}
for p,sg in ((.1,.2),(.1,.3),(.2,.3),(.3,.3),(.45,.3)):
    row=[]
    for kind in ('side','scatter'):
        R=[run(32,64,p,sg,kind,s) for s in range(400)]; q=np.array([r for r in R if r]); row.append((len(q)/400,q[:,0].mean(),q[:,0].std(),q[:,1].mean()))
    out[f'{p}:{sg}']=row; A,B=row; print(f'p={p} sigma={sg} p/s={p/sg:.2f}: weak share of boundary partition {A[1]:.2f}+-{A[2]:.2f} scattered {B[1]:.2f}+-{B[2]:.2f} (density {A[3]:.2f}); usable snapshots {A[0]:.2f} {B[0]:.2f}; separation {(A[1]-B[1])/np.hypot(A[2],B[2]):.1f} sd per snapshot',flush=True)
json.dump(out,open('results/chip_check.json','w'))
