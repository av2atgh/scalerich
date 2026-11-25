"""Critical split noise sigma_c(d) for several split laws: roots of 2E[U^s]=1 near k*2pi/ln2, beta=max_k Re; side: (beta+d-1)/d=1/2."""
import numpy as np, json
from scipy.special import betaln, erf
from scipy.optimize import brentq
L2=np.log(2); W=2*np.pi/L2; x,w=np.polynomial.legendre.leggauss(1500)
def law(name,s):
    if name=='two-point': return np.array([.5-s,.5+s]),np.array([.5,.5])
    if name=='uniform': h=s*3**.5; return .5+h*x,w/2
    if name=='triangular': h=s*6**.5; p=(1-abs(x)); return .5+h*x,w*p/np.sum(w*p)
    if name=='normal': h=min(.499,8*s); u=.5+h*x; p=np.exp(-(u-.5)**2/2/s**2); return u,w*p/np.sum(w*p)
    if name=='beta': a=(1/(4*s*s)-1)/2; h=min(.4999,9*s); u=.5+h*x; p=np.exp((a-1)*np.log(4*u*(1-u))); return u,w*p/np.sum(w*p)
def roots(name,s,K=25):
    u,p=law(name,s); lu=np.log(u); out=[]
    for k in range(1,K+1):
        z=complex(max(-3,1-8*np.pi**2*s*s*k*k/L2**3),k*W)
        for _ in range(80):
            e=p*np.exp(z*lu); f=2*e.sum()-1; d=2*(e*lu).sum(); st=f/d; st*=min(1,.3/abs(st)); z-=st
            if abs(st)<1e-11: break
        if abs(f)<1e-8 and abs(z.imag-k*W)<.5*W: out.append((k,z.real,z.imag))
    return out
def beta(name,s,K=25): r=roots(name,s,K); return max(r,key=lambda q:q[1])
if __name__=='__main__':
    S0=L2**1.5/(4*np.pi); print('formula sigma_c',[round(S0*d**.5,4) for d in (1,2,3)]); out={'formula':S0}
    for n in ('beta','normal','triangular','uniform','two-point'):
        o=[]
        for d in (1,2,3):
            f=lambda s:(beta(n,s)[1]+d-1)/d-.5
            try: o.append(round(brentq(f,.015,.14,xtol=1e-6),4))
            except ValueError: o.append(None)
        # leading harmonic used
        print(n,o,'harmonic at .055:',[tuple(np.round(q,3)) for q in sorted(roots(n,.055,60),key=lambda q:-q[1])[:3]]); out[n]=o
    sg=np.linspace(.015,.1,40); out['curves']={n:[beta(n,s)[1] for s in sg] for n in ('beta','normal','triangular','uniform')}; out['sg']=sg.tolist()
    json.dump(out,open('results/laws.json','w'),indent=1)
