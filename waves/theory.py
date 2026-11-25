"""Leading Mellin roots of largest-first (threshold) division with Beta(a,a) split fractions.
Area mode: 2 E[U^s] = 1.  Long-side-cut rectangles: state (A, z = ln w/h); transfer operator
 K_s g(z) = 2 E[U^s g(z')], z' = z + ln U (z>0: vertical cut) or z - ln U (z<0);
 roots of eigenvalue(K_s) = 1 in the sectors even / odd under z -> -z."""
import numpy as np, json
from scipy.special import loggamma, betaln
from scipy.optimize import newton, brentq
import cmath, math
W=2*math.pi/math.log(2)
def area_root(a,g=None):
    f=lambda s: loggamma(2*a)+loggamma(a+s)-loggamma(a)-loggamma(2*a+s)+math.log(2)+2j*math.pi
    s=g if g is not None else 0.3+1j*W
    for _ in range(100):
        d=(f(s+1e-6)-f(s-1e-6))/2e-6; ds=f(s)/d; s-=ds
        if abs(ds)<1e-12: break
    return s
def op(a,s,sector,n=700,Y=None):
    if Y is None: Y=max(2.2, math.log(2)+ 9/math.sqrt(a)*1.2)
    h=Y/n; y=(np.arange(n)+.5)*h
    def k(v):   # v = y + ln u, density in v
        lu=v-y[:,None]; ok=lu<-1e-12
        l=np.where(ok,lu,-1.)
        return np.where(ok,2*np.exp((a-1)*l+(a-1)*np.log1p(-np.exp(l))-betaln(a,a)+(s+1)*l),0)
    return h*(k(y[None,:])+(1 if sector=='even' else -1)*k(-y[None,:]))
def mode_root(a,sector,s0,n=700):
    """Newton on the eigenvalue of K_s closest to 1 (excludes nothing: start near the wanted root)."""
    F=lambda s:(lambda e:e[np.argmin(abs(e-1))]-1)(np.linalg.eigvals(op(a,s,sector,n)))
    s=s0
    for _ in range(30):
        f=F(s); d=(F(s+1e-4)-f)/1e-4; ds=f/d
        if abs(ds)>.15: ds*=.15/abs(ds)
        s-=ds
        if abs(ds)<1e-7: break
    return s,abs(F(s))
if __name__=='__main__':
    out={}
    for a in (10,15,20,25,30,35,45,60,120,200):
        ar=area_root(a, None if a>=30 else 0.0+1j*W)
        g=1-(1-ar.real)/2+1j*W/2
        ev=mode_root(a,'even',g,400); od=mode_root(a,'odd',g,400)
        print(a,'area',np.round(ar,4),'even',np.round(ev[0],4),'%.1e'%ev[1],'odd',np.round(od[0],4),'%.1e'%od[1],flush=True)
        out[a]=dict(area=[ar.real,ar.imag],even=[ev[0].real,ev[0].imag],odd=[od[0].real,od[0].imag])
    json.dump(out,open('results/theory.json','w'),indent=1)
