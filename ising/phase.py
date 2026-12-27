"""phase.py l samples sweeps c1,c2,..  T_c of the full spin model (rule 'side', p=c/l) from R=8/16 crossings of xi/L."""
import sys, json, time, os
from fss import *
from analyze import fits, quot
from scipy.optimize import brentq
l,S,ns=map(int,sys.argv[1:4]); out={}
def run(R,c,Ts,S,ns):
    A=np.zeros((len(Ts),S,11))
    for sd in range(S):
        n,I,J,g,w,cs=full(R,l,c/l,'side',sd+10**4*R); s=np.ones(n,np.int8)
        for a,T in enumerate(Ts): A[a,sd]=mc(n,I,J,g,1/T,w,cs,s,max(60,ns//6),ns,sd*100+a+1)
    return A
for c in map(float,sys.argv[4].split(',')):
    t=time.time(); T2=brentq(lambda T:c*float(m1sq(T))/T-.3503,.05,TC0-1e-9)
    lo,hi=.5*T2,min(1.05*T2,TC0); 
    for _ in range(6):
        T=(lo+hi)/2; xi=observables(run(8,c,[T],16,200)[0],8)[1]
        lo,hi=(T,hi) if xi>.78 else (lo,T)
    T0=(lo+hi)/2; Ts=T0*np.array([.965,1,1.035]); f=[]
    A8=run(8,c,Ts,3*S,ns); A16=run(16,c,Ts,S,ns)
    def tc(r):
        F=[]
        for A,R in ((A8,8),(A16,16)):
            B=A if r is None else A[:,np.random.default_rng(r+R).integers(0,A.shape[1],A.shape[1])]
            o=np.array([observables(B[a],R)[1] for a in range(3)]); F.append(np.polyfit(Ts,np.log(o),2))
        g=np.linspace(Ts[0]*.95,Ts[-1]*1.05,2001); d=np.polyval(F[0],g)-np.polyval(F[1],g); s=np.where(np.diff(np.sign(d)))[0]
        return g[s[np.argmin(abs(g[s]-T0))]] if len(s) else np.nan
    T=tc(None); e=np.nanstd([tc(r) for r in range(100)]); out[c]=[T,e,T2]
    print(f'l={l} c={c} p={c/l:.4f} Tc={T:.4f}({e:.4f}) superspin limit {T2:.4f}  {time.time()-t:.0f}s',flush=True)
    json.dump(out,open(f'results/phase_l{l}.json','w'))
