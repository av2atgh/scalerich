"""No random fields: sigma=1e-5 only breaks ties (delta*<a> >> sigma). Jumps set by the walls. nofield.py d L samples p,p rule"""
import sys
from bark_nd import *
from flow import ml
d,L,ns=map(int,sys.argv[1:4]); P=[float(x) for x in sys.argv[4].split(',')]; rule=sys.argv[5] if len(sys.argv)>5 else 'side'; sg=1e-5; N=L**d; a=64
for p in P:
    D=[x for x in (3e-6,1e-5,3e-5,1e-4) if x*N/4>2.5*d*p]; R={k:[] for k in D}
    for sd in range(ns):
        if rule=='grid':
            g=np.indices((L,)*d)//(8 if d==2 else 4); m=L//(8 if d==2 else 4); lab=sum(g[i]*m**i for i in range(d))
        else: lab=(part2 if d==2 else part3)(L,N//a,sd,2)
        h=np.random.default_rng(sd+99).normal(0,sg,N).astype(np.float32); r,q=order(L,d,walls(lab),p,h)
        e,c=np.unique(np.round(r[N//4:3*N//4],2),return_counts=True)
        for k in D: R[k].append(jumps(r,k))
    for k in D:
        S=np.concatenate(R[k])/a; S=S[S>=.25]
        print(rule,d,L,'p',p,'delta',k,'n',len(S),'mean %.1f'%S.mean(),'<S2>/<S> %.0f'%(np.mean(S**2)/S.mean()),'max %.0f'%S.max(),'2p/delta/a %.0f'%(2*p/k/a),'slopes 1-4,4-16,16-64,64-256:',[round(float(ml(S[(S>=lo)&(S<4*lo)],lo,4*lo)),2) for lo in (1,4,16,64)],flush=True)
    np.savez_compressed(f'results/nofield_{rule}_d{d}_L{L}_{p}.npz',**{f'{k:.0e}':np.concatenate(R[k]) for k in D})
