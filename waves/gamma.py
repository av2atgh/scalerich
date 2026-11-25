"""Area-weighted selection, exact halving, continuous time (cell of area A cut at rate A).
Number of cuts: m(t)=t exactly (Poisson). t*E[sum A^2]: oscillation after removing c + d/t."""
from mpmath import mp, mpf
import numpy as np
def S(t,q=2):
    c=mpf(1);tot=mpf(0);k=0;p=mpf(1)
    while True:
        term=c*p; tot+=term
        if k>4*t+60 and abs(term)<mpf(10)**-60: return tot
        c=c*(mpf(2)**(1-q-k)-1)/(k+1);k+=1;p*=t
for t0 in (512,1024):
    mp.dps=int(t0*2*0.9)+80
    t=t0*2**np.linspace(0,1,17); v=np.array([float(mpf(u)*S(mpf(float(u)))) for u in t])
    M=np.column_stack([t**-0.,1/t,1/t**2]); r=v-M@np.linalg.lstsq(M,v,rcond=None)[0]
    print(t0,'mean',v.mean(),'residual relative ptp',np.ptp(r)/v.mean())
