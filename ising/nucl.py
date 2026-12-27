"""Share of domains that start to reverse without any reversed site in contact (nucleation), bulk runs, reversed fraction .25-.75: nucl.py d L"""
import sys
from bark_nd import *
@nb.njit(cache=True)
def share(L,d,lab,seq,lo,hi):
    n=L**d; s=np.zeros(n,np.bool_); seen=np.zeros(lab.max()+1,np.bool_); st=np.array([L**(d-1-a) for a in range(d)]); N=0; M=0
    for t in range(n):
        i=seq[t]; c=lab[i]
        if not seen[c]:
            seen[c]=True
            if lo*n<=t<hi*n:
                M+=1; z=True
                for a in range(d):
                    x=(i//st[a])%L
                    if s[i+st[a] if x<L-1 else i-(L-1)*st[a]] or s[i-st[a] if x>0 else i+(L-1)*st[a]]: z=False
                N+=z
        s[i]=True
    return N,M
d,L=map(int,sys.argv[1:3])
for ps in ((.5,.8,1.,1.2,1.5,2.) if d==2 else (.2,.35,.5,.7,1.,1.5)):
    v=[]
    for sd in range(3):
        lab=(part2 if d==2 else part3)(L,L**d//64,sd,2); h=np.random.default_rng(sd+99).normal(0,.3,L**d).astype(np.float32); a,b=share(L,d,lab.ravel(),order(L,d,walls(lab),ps*.3,h)[1],.25,.75); v.append(a/b)
    print(d,L,ps,'nucleated share of domains %.4f(%.4f)'%(np.mean(v),np.std(v)/3**.5),flush=True)
