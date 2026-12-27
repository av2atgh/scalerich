"""Global width of the seeded front against L: width.py d L samples p/s,..  [seed0]; windows at mean advance .15-.55 L; both heights (envelope, column mass)"""
import sys; a=sys.argv
from rough import *
d,L,ns=map(int,a[1:4]); s0=int(a[5]) if len(a)>5 else 1000; nw=4
for ps in map(float,a[4].split(',')):
    R=[]
    for sd in range(s0,s0+ns):
        lab=(part2 if d==2 else part3)(L,L**d//64,sd,2); h=np.random.default_rng(sd+99).normal(0,.3,L**d).astype(np.float32); o,om,c,b,g=grow(L,d,walls(lab),ps*.3,h,nw,.15*L,.55*L)
        R.append([[o[w].std(),om[w].std()] if b[w]>-1e8 else [np.nan]*2 for w in range(nw)])
    np.save(f'results/width_d{d}_L{L}_{ps}_s{s0}.npy',np.array(R)); print(d,L,ps,np.nanmean(R,0).round(1).tolist(),'reached last window',np.isfinite(np.array(R)[:,-1,0]).mean().round(2),flush=True)
