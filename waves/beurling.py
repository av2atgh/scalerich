"""Cells as generalized integers: words over {r,1-r}; primes = Lyndon words. Check (i) psi_D = sum over primes powers = sum_rho x^rho/rho + ln(r(1-r)),
(ii) Lyndon count reproduces it, (iii) N(x) from the multiset (Beurling) product."""
import numpy as np, json
from math import log, comb, gcd
def roots(r,T):
    q=1-r; s=(np.linspace(-3,1.05,60)[:,None]+1j*np.arange(0.3,T,0.15)[None,:]).ravel()
    for _ in range(60):
        f=1-r**s-q**s; d=-(r**s*log(r)+q**s*log(q)); st=f/d; s=s-np.clip(abs(st),0,1)*np.exp(1j*np.angle(st))
    ok=(abs(1-r**s-q**s)<1e-9)&(s.imag>0.01)&(s.imag<T); u=np.unique(np.round(s[ok],6)); return u[np.argsort(u.imag)]
def mob(n):
    m=1;p=2
    while n>1:
        if n%p==0:
            n//=p
            if n%p==0: return 0
            m=-m
        p+=1
    return m
def lyndon(a,b):  # number of Lyndon words with a letters r and b letters q
    g=gcd(a,b); n=a+b
    return sum(mob(k)*comb(n//k,a//k) for k in range(1,g+1) if g%k==0)//n
def psi_primes(x,r):
    lr,lq=-log(r),-log(1-r);t=0.;a=0;X=log(x);pi=0
    while a*lr<=X+1e-12:
        b=0
        while a*lr+b*lq<=X+1e-12:
            if a+b>0:
                L=lyndon(a,b);nm=a*lr+b*lq;t+=L*nm*int((X+1e-12)//nm);pi+=L
            b+=1
        a+=1
    return t,pi
out=[]
for r in (1/3,0.3,(5**.5-1)/2):
    z=roots(r,1500)
    for x in (1234.5,54321.7,3.3e6):
        t,pi=psi_primes(x,r); e=x+log(r*(1-r))+(2*(x**z/z).real).sum()
        out.append((r,x,t,e,pi)); print('r %.4f x %.1f psi(primes) %.1f  explicit %.1f  x alone %.1f | prime cells %d, x/ln x %.0f'%(r,x,t,e,x,pi,x/log(x)))
json.dump(out,open('results/beurling.json','w'))
