"""Smilansky (2022) gap formula vs 1D Kakutani r = 0.3 (flow normalisation) and |lam2| table. See NOTES.md, Smilansky section."""
import numpy as np, heapq
from math import log
from scipy.integrate import quad
a=0.3; H=-a*log(a)-(1-a)*log(1-a); bins=np.linspace(a,1,8)
th=np.array([quad(lambda t:(a*(t>a)+(1-a)*(t>1-a))/(H*t*t),bins[i],bins[i+1])[0] for i in range(7)])
h=[-1.0]; acc=[]; cnt=[]
for s in np.exp(-np.linspace(9,13.5,300)):   # thresholds, N ~ 1/(H s)
    while -h[0]>s:
        L0=-heapq.heappop(h); heapq.heappush(h,-a*L0); heapq.heappush(h,-(1-a)*L0)
    x=-np.array(h)/s; acc.append(np.histogram(x,bins)[0]*s); cnt.append(len(h)*s)
print('theory count density per bin',th.round(3),'total',th.sum().round(3),' 1/H=',round(1/H,3))
print('flow avg                   ',np.mean(acc,0).round(3),'total',np.mean(cnt).round(3))
print('sd over s                  ',np.std(acc,0).round(3))

# --- eigenvalue table ---
from math import gcd, log
print("p q  theta   |lam2|  delta=ln|l2|/ln th  alpha_HU=1-2delta")
for p in range(1,9):
    for q in range(1,p+1):
        if gcd(p,q)!=1: continue
        if p==q: print(1,1,'periodic'); continue
        c=np.zeros(p+1); c[0]=1; c[q]-=1; c[p]-=1
        r=np.roots(c); th=max(r.real[abs(r.imag)<1e-9]); mods=sorted(abs(r))[::-1]
        l2=mods[1]; d=log(l2)/log(th)
        tag='PISOT-irr' if l2<1-1e-9 else ('unimod' if abs(l2-1)<1e-9 else '')
        if p<=6 or tag: print(p,q,round(th,4),round(l2,4),round(d,3),round(1-2*d,3),tag)
