"""Collapse fit on synthetic jumps with known tau, Delta: density S^-tau g(S/S0), S0=c delta^-Delta, exponential or shouldered cutoff, sizes discretised by domains"""
import sys; sys.path.insert(0,'.')
import numpy as np, collapse as c
from flow import ml
g=np.random.default_rng(1); K=c.K
def draw(n,tau,S0,shape):
    out=[]
    while sum(map(len,out))<n:
        lo,hi=.25,S0*12; u=g.random(200000); x=(lo**(1-tau)+u*(hi**(1-tau)-lo**(1-tau)))**(1/(1-tau)); y=x/S0; w=np.exp(-y) if shape=='exp' else (1+3*y)*np.exp(-y**1.5*1.5)/2.2; out.append(x[g.random(len(x))<w])
    return np.concatenate(out)[:n]
for tau,D,sh in ((1.11,.75,'exp'),(1.11,.75,'bump'),(1.27,.69,'exp'),(1.27,.69,'bump'),(1.5,.67,'bump')):
    R=[];Q=[]
    for rep in range(4):
        z={f'{k:.0e}_0':draw(int(3000*(k/3e-7)**.45),tau,.03*k**-D,sh)*64 for k in K}
        R.append(np.mean([c.best(c.curves(z,[0],a,k_)).x for a,k_ in ((3,K),(10,K),(3,K[1:]),(10,K[1:]))],0)); s=np.concatenate([z[f'{k:.0e}_0'] for k in K[:2]])/64; Q.append([ml(s[(s>=l)&(s<4*l)],l,4*l) for l in (4,16)])
    print('true',tau,D,sh,'collapse tau %.3f(%.3f) Delta %.3f(%.3f)'%(np.mean(R,0)[0],np.std(R,0)[0],np.mean(R,0)[1],np.std(R,0)[1]),'slopes 4-16,16-64',np.mean(Q,0).round(2),flush=True)
