"""Demagnetised avalanches, L=2048, l=8 (65536 domains), sigma=.3. usage: bark_demag.py p/sigma samples"""
import sys
from bark_power import *
L=2048; N=65536; sg=.3; ps=float(sys.argv[1]); ns=int(sys.argv[2]); a=L*L/N; R=[]; t0=time.time(); out={}
for sd in range(ns): Jr,Jd=couple(partition(L,N,'side',sd),ps*sg); R.append(order(L,Jr,Jd,np.random.default_rng(sd+9).normal(0,sg,L*L))[0])
for kap in (0,1e-7,3e-7,1e-6,3e-6,1e-5,3e-5):
    S=np.concatenate([jumps(r,kap) for r in R]); B=S[S>=a/4]
    if len(B)<20: print(ps,kap,'n',len(B),'largest/N',(max(S) if len(S) else 0)/L/L); continue
    c=np.mean(B**2.)/B.mean(); T=[tau(S,lo*a,hi*a) for lo,hi in ((3,30),(10,100),(30,300),(100,1000))]
    out[str(kap)]=S[S>=a/4].tolist() 
    print(f'p/s={ps} kap={kap:.0e} n={len(B)} cutoff <S2>/<S>/a={c/a:.0f} max/a={B.max()/a:.0f} tau 3-30|10-100|30-300|100-1000: '+' '.join(f'{x[0]:.2f}({x[1]:.2f})' for x in T),flush=True)
json.dump(out,open(f'results/demag_p{ps}.json','w')); print(round(time.time()-t0),'s')
