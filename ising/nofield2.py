"""sigma=0 (ties only): levels at which jumps start, domains per jump against L, and p-dependence"""
from bark_nd import *
import sys
d=int(sys.argv[1]); a=64
def run(L,p,rule,ns,k):
    N=L**d; S=[]; lev=[]; T=[]
    for sd in range(ns):
        if rule=='grid': e=8 if d==2 else 4; g=np.indices((L,)*d)//e; m=L//e; lab=sum(g[i]*m**i for i in range(d))
        else: lab=(part2 if d==2 else part3)(L,N//a,sd,2)
        r,q=order(L,d,walls(lab),p,np.random.default_rng(sd+99).normal(0,1e-5,N).astype(np.float32)); e_=r.astype(float)+k*np.arange(N); R=np.maximum.accumulate(e_); st=np.r_[0,np.where(R[1:]>R[:-1]+1e-9)[0]+1]; z=np.diff(np.r_[st,N])
        w=(st>N//4)&(st<3*N//4); S.append(z[w]/a); lev.append(np.round(r[st[w]],2)); T.append(z.max()/N)
    S=np.concatenate(S); lev=np.concatenate(lev); u,c=np.unique(lev,return_counts=True); i=np.argsort(-c)[:4]
    W=np.average(S,weights=S) if len(S) else 0
    print(rule,d,'L',L,'p',p,'n',len(S),'mean %.1f weighted %.1f max %.0f'%(S.mean() if len(S) else 0,W,S.max(initial=0)),'spins-weighted by start level',{float(u[j]):(int(c[j]),round(float(S[lev==u[j]].sum()/S.sum()),2)) for j in i},'quantiles 10/50/90',np.quantile(S,[.1,.5,.9]).round(1) if len(S) else '','largest/N %.2f'%np.mean(T),flush=True)
if d==2:
    for p in (.1,.2,.3,.36,.45,.55,.6,.9): run(1024,p,'side',2,1e-4)
    for L in (256,512,2048,4096): run(L,.6,'side',{256:20,512:8,2048:2,4096:1}[L],1e-4)
    for L in (512,1024,2048): run(L,.6,'grid',1,1e-4)
else:
    for p in (.1,.2,.3,.36,.45,.55,.6,.9): run(96,p,'side',2,1e-4)
    for L in (64,128,192): run(L,.6,'side',{64:8,128:3,192:1}[L],3e-5)
