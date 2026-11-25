"""Rule: inside every square of side l place squares of sides l/2, l/3, l/4, ... (shelf k, height 2^-k, holds n=2^k..2^(k+1)-1), discard the rest.
Squares of side >= 1/x: even-depth count - odd-depth count should equal Mertens M(x)=sum mu(n); total ~ x^D, zeta(D)=2."""
import numpy as np, mpmath as mp, json
# 1. the packing: shelf widths and heights
w=[sum(1/n for n in range(2**k,2**(k+1))) for k in range(1,16)]
print('max shelf width',max(w),'sum heights ->',sum(2.0**-k for k in range(1,16)),'area kept',float(mp.zeta(2)-1))
# 2. genealogical simulation by explicit enumeration of squares, no number theory (counts by depth parity per side 1/m)
X=10**6
tot=np.zeros(X+1,dtype=np.int64); sg=np.zeros(X+1,dtype=np.int64); tot[1]=sg[1]=1
for m in range(1,X//2+1):           # a square of side 1/m places one of side 1/(m n), n>=2
    tot[2*m::m]+=tot[m]; sg[2*m::m]-=sg[m]
T=np.cumsum(tot);S=np.cumsum(sg)
# independent Mobius by sieve
mu=np.ones(X+1,dtype=np.int64);pr=np.ones(X+1,bool)
for p in range(2,X+1):
    if pr[p]:
        pr[2*p::p]=False; mu[p::p]*=-1
        if p*p<=X: mu[p*p::p*p]=0
mu[0]=0; print('parity count == Mobius sum for every side 1/m up to 1e6:',bool((sg[1:]==mu[1:]).all()),' M(1e6)=',S[-1])
D=mp.findroot(lambda s:mp.zeta(s)-2,1.7); c=-1/(D*mp.zeta(D,derivative=1))
print('D',D,' total/x^D at 1e4,1e5,1e6:',[float(T[x]/mp.mpf(x)**D) for x in (10**4,10**5,10**6)],'pred',float(c))
# 3. explicit formula
K=300; mp.mp.dps=20
z=[mp.zetazero(k) for k in range(1,K+1)]; co=[1/(r*mp.zeta(r,derivative=1)) for r in z]
z=np.array([complex(r) for r in z]);co=np.array([complex(q) for q in co])
def ex(x): return -2+(2*(co*x**z).real).sum()
for x in (1000.5,10000.5,100000.5,900000.5): print('x',x,'black-white',S[int(x)],'300 zeros: %.1f'%ex(x))
# 4. blind: extract frequencies from parity count spectrum
lx=np.linspace(np.log(50),np.log(X-1),200000); y=S[np.exp(lx).astype(int)]/np.exp(lx/2); win=np.hanning(len(lx)); om=np.arange(10,45,0.02)
P=np.abs(np.array([np.sum(y*win*np.exp(-1j*o*lx)) for o in om])); pk=[i for i in range(1,len(om)-1) if P[i]>P[i-1] and P[i]>P[i+1] and P[i]>0.12*P.max()]
print('peaks',np.round(om[pk],2)); print('zeros',np.round(z.imag[:10],2))
json.dump(dict(peaks=om[pk].tolist()),open('results/zeta_rule.json','w'))
np.savez('results/zeta_rule_spec.npz',om=om,P=P,g=z.imag,x=np.exp(lx[::20]),S=S[np.exp(lx[::20]).astype(int)])
