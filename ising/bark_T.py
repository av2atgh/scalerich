"""Barkhausen jumps at finite temperature (heat-bath dynamics, no random field). l=16, 256 domains, c=pl=1 (T2=1.61 at this l).
A jump = a domain switching between |m_c| > .5 m0 of opposite signs. (i) field ramp -h..h  (ii) zero field, start saturated."""
import numpy as np, numba as nb, sys, json
from model import *
@nb.njit(cache=True)
def dyn(L,Jr,Jd,cell,nc,area,T,H0,H1,nt,thr,seed):
    np.random.seed(seed); s=-np.ones((L,L),np.int8); M=np.zeros(nc); st=-np.ones(nc,np.int8); M-=area
    ev_t=[]; ev_c=[]; mt=np.zeros(nt); tot=-float(L*L)
    for t in range(nt):
        H=H0+(H1-H0)*t/nt
        for par in range(2):
            for x in range(L):
                for y in range((x+par)%2,L,2):
                    f=Jr[x,y]*s[x,(y+1)%L]+Jr[x,y-1]*s[x,y-1]+Jd[x,y]*s[(x+1)%L,y]+Jd[x-1,y]*s[x-1,y]+H
                    v=1 if np.random.random()<1/(1+np.exp(-2*f/T)) else -1
                    if v!=s[x,y]: s[x,y]=v; M[cell[x,y]]+=2*v; tot+=2*v
        mt[t]=tot/L/L
        for c in range(nc):
            if M[c]*st[c]<-thr*area[c]: st[c]=-st[c]; ev_t.append(t); ev_c.append(c)
    return np.array(ev_t),np.array(ev_c),mt
if __name__=='__main__':
    L=256; N=256; p=1/16; out={}
    lab=partition(L,N,'side',int(sys.argv[2]) if len(sys.argv)>2 else 1); I,J,W=bonds(lab); n=L*L; Jd=np.where(W[:n],p,1.).reshape(L,L); Jr=np.where(W[n:],p,1.).reshape(L,L); a=np.bincount(lab.ravel()).astype(float)
    w=np.array([min(np.ptp(np.where((lab==c).any(1))[0]),np.ptp(np.where((lab==c).any(0))[0]))+1 for c in range(N)])
    i,j,_=contacts(lab); nt=int(sys.argv[1]); rng=np.random.default_rng(0)
    for T in (1.2,1.9,2.6):
        m0=(1-np.sinh(2/T)**-4)**.125 if T<TC0 else .5
        t,c,m=dyn(L,Jr,Jd,lab,N,a,T,-.6,.6,nt,.5*m0,1)
        first=np.full(N,-1.); last=np.full(N,-1.)
        for q,k in zip(t,c):
            if first[k]<0: first[k]=q
            last[k]=q
        ok=last>=0; dt=abs(last[i]-last[j])[ok[i]&ok[j]]; perm=np.concatenate([(lambda z:abs(z[i]-z[j]))(rng.permutation(last)) for _ in range(50)])
        H=lambda q:-.6+1.2*q/nt
        big=w>=8
        print(f'T={T} RAMP: switches/domain {len(t)/N:.2f} (width>=8: {np.bincount(c,minlength=N)[big].mean():.2f}); final switching field median {H(np.median(last[big])):.3f}; <A^2>/<A>^2 over jumps {np.mean(a[c]**2)/np.mean(a[c])**2:.2f} domains {np.mean(a**2)/a.mean()**2:.2f}; median |dt| touching {np.median(dt):.0f} vs shuffled {np.median(perm):.0f} sweeps; corr(field,ln area) {np.corrcoef(last[ok],np.log(a[ok]))[0,1]:.2f}')
        t,c,m=dyn(L,Jr,Jd,lab,N,a,T,0.,0.,nt//2,.5*m0,2); k=np.bincount(c,minlength=N)
        z=k>0; sl=np.polyfit(w[z],np.log(k[z]),1)[0] if z.sum()>9 else np.nan; tau=T*(2/T+np.log(np.tanh(1/T))) if T<TC0 else 0
        print(f'        H=0 : |m| end {abs(m[-nt//10:].mean()):.3f}; jumps {len(t)}, domains that switch {z.mean():.2f}, width of switching domains (jump-weighted) {np.mean(w[c]) if len(c) else 0:.1f} vs all {w.mean():.1f}; d ln(rate)/dw {sl:.3f} (surface tension/T {tau/T:.3f}); <A> jumps/<a> {a[c].mean()/a.mean() if len(c) else 0:.2f}',flush=True)
