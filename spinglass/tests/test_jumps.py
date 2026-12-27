"""jumps.py against (1) the ferromagnetic code of ../ising, (2) a brute-force dense simulation for p<0."""
import sys, os; sys.path.insert(0,os.path.join(os.path.dirname(__file__),'..'))
from jumps import *; from bark_nd import order, jumps
def brute(lab,p,h,delta):
    N,J=lattice(lab,p); n=lab.size; s=-np.ones(n); H=-1e9; out=[]; m=0; g=0
    while True:
        u=-s*((J*s[N]).sum(1)+h+H-delta*m)-delta/2; i=u.argmax()
        if u[i]<=1e-9:
            if g: out.append((S,g))
            if m==n: return np.array(out).T
            q=s<0; v=((J*s[N]).sum(1)+h)[q].max(); H=-v+delta*(m+.5)+2e-9; S=g=0; continue
        s[i]=-s[i]; m+=int(s[i]); S+=int(s[i]); g+=1
k=nbk=0
for d,L,a in ((2,20,25),(3,8,32)):
    for sd in range(3):
        lab=cells(L,a,sd,d); W=walls(lab)
        for p in (.3,.6):
            h=np.random.default_rng(sd).normal(0,.3,L**d); A=run(lab,p,.3,1e-3,sd); B=jumps(order(L,d,W,p,h.astype(np.float32))[0],1e-3,0,1); assert A[3].sum()==0 and len(A[0])==len(B) and (A[0]==B).all(),(d,sd,p)
        for p in (-.1,-.4,-.8):
            for de in (0,2e-3):
                h=np.random.default_rng(sd).normal(0,.3,L**d); A=run(lab,p,.3,de,sd); B=brute(lab,p,h,de); assert A[0].shape==B[0].shape and (A[0]==B[0]).all() and (A[1]==B[1]).all(),(d,sd,p,de); assert A[0].sum()==L**d; k+=1; nbk+=A[3].sum()
print('p>0 = ../ising code PASS; p<0 = brute force,',k,'cases PASS, back-flips seen',nbk)
