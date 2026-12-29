"""Independent brute force of the T=0 dynamics (dense arrays, no heap) against order()+jumps(), the two seeded() and rough.grow(); and check of the no-back-flip assumption."""
import sys; sys.path.insert(0,'.')
from bark_nd import *
import limit_nd, limit, rough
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
def front(L,d,W,p,h):
    """front from the face x=0: the least stable spin in contact with it reverses, no contact through the box edge along x"""
    s=-np.ones((L,)*d); s[0]=1; need=[]; seq=[]
    while True:
        c=np.zeros(s.shape,bool); c[1:]|=s[:-1]>0; c[:-1]|=s[1:]>0
        for k in range(1,d): c|=(np.roll(s,1,k)>0)|(np.roll(s,-1,k)>0)
        t=s.copy(); f=h.reshape(s.shape).astype(float).copy()
        for k in range(d):
            J=np.where(W[k].reshape(s.shape),p,1.); u,v=np.roll(t,-1,k),np.roll(J*t,1,k)
            if k==0: u[-1]=-1; v[0]=-J[-1]          # the far face never feels the seed
            f+=J*u+v
        f=np.where(c&(s<0),f,-np.inf).ravel(); i=f.argmax()
        if i//L**(d-1)>=L-1: return np.array(need),np.array(seq)
        need.append(-f[i]); seq.append(i); s.flat[i]=1
def windows(L,d,need,seq,nw,x0,x1):
    """heights of the most strongly pinned front in each window of mean advance"""
    A=L**(d-1); top=np.zeros(A,int); mas=np.zeros(A,int); best=np.full(nw,-1e9); O=np.zeros((nw,A),int); M=np.zeros((nw,A),int)
    for t,(r,i) in enumerate(zip(need,seq)):
        if t/A>=x1: break
        if t/A>=x0:
            w=int((t/A-x0)/(x1-x0)*nw)
            if r>best[w]: best[w]=r; O[w]=top; M[w]=mas
        mas[i%A]+=1; top[i%A]=max(top[i%A],i//A)
    return O,M
if __name__=='__main__':
    n=0
    for d,L,a in ((2,24,36),(3,10,40)):
        for sd in range(4):
            W=walls((part2 if d==2 else part3)(L,L**d//a,sd,2)); h=np.random.default_rng(sd).normal(0,.3,L**d)
            for p in (.1,.3,.6):
                r,q=front(L,d,W,p,h); u=limit_nd.seeded(L,d,W,p,h); assert len(u)==len(r) and np.allclose(u,r,atol=1e-6),('limit_nd',d,sd,p,len(u),len(r))
                if d==2: v=limit.seeded(L,W,p,h)[L:]; assert len(v)==len(r) and np.allclose(v,r,atol=1e-6),('limit',sd,p)
                o,m,_,_,ok=rough.grow(L,d,W,p,h.astype(np.float32),4,.15*L,.55*L); O,M=windows(L,d,r,q,4,.15*L,.55*L); n+=ok
                if ok: assert (o==O).all() and (m==M).all(),('grow',d,sd,p)
    print('seeded() and grow() = brute force, d=2,3: PASS; grow compared in',n,'of 24'); assert n>=12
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
