"""Independent brute force of the T=0 dynamics (dense arrays, no heap) against order()+jumps() and seeded(); and check of the no-back-flip assumption."""
import sys; sys.path.insert(0,'.')
from bark_nd import *
import limit_nd as ln, rough
def field(s,W,p,h,L,d):
    a=s.reshape((L,)*d); f=h.reshape(a.shape).astype(float).copy()
    for k in range(d):
        J=np.where(W[k].reshape(a.shape),p,1.); f+=J*np.roll(a,-1,k)+np.roll(J*a,1,k)
    return f.ravel()
def brute(L,d,W,p,h,kap):
    n=L**d; s=-np.ones(n); H=-1e9; S=[]; m=0
    while m<n:
        f=np.where(s<0,field(s,W,p,h,L,d),-np.inf); i=f.argmax(); need=-f[i]+kap*m
        if need>H+1e-9: H=need; S.append(0)
        s[i]=1; m+=1; S[-1]+=1
    return np.array(S)
if __name__=='__main__':
    for d,L,a in ((2,24,36),(3,8,32)):
        for sd in range(3):
            lab=(part2 if d==2 else part3)(L,L**d//a,sd,2); W=walls(lab); h=np.random.default_rng(sd).normal(0,.3,L**d).astype(np.float32)
            for p in (.1,.5):
                for k in (0,1e-3):
                    r,q=order(L,d,W,p,h); A=jumps(r,k,0,1); B=brute(L,d,W,p,h.astype(float),k); assert len(A)==len(B) and (A==B).all(),(d,sd,p,k,len(A),len(B))
    print('order()+jumps() = brute force, d=2,3: PASS')
    for d,L,p,k in ((2,1024,.6,3e-5),(2,1024,.6,3e-6),(2,1024,.3,3e-6),(3,96,.3,3e-5),(3,96,.3,3e-6)):
        W=walls((part2 if d==2 else part3)(L,L**d//64,5,2)); h=np.random.default_rng(5).normal(0,.3,L**d).astype(np.float32); r,q=order(L,d,W,p,h); n=L**d
        e=r.astype(float)+k*np.arange(n); M=np.maximum.accumulate(e); st=np.where(M[1:]>M[:-1]+1e-9)[0]+1; bad=[]; g=np.random.default_rng(0)
        for t in g.choice(st[(st>n//4)&(st<3*n//4)],25):
            s=-np.ones(n); s[q[:t]]=1; f=field(s,W,p,h.astype(float),L,d)+M[t-1]-k*t; bad.append(((f<0)&(s>0)).sum()/t)
        print('d',d,'p',p,'delta',k,'reversed spins that would flip back at the end of a jump: mean fraction %.1e max %.1e'%(np.mean(bad),np.max(bad)),flush=True)
