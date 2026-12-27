"""Roughness of a seeded front. rough.py d L samples p/s,p/s,...
Face x=0 starts reversed; extremal dynamics restricted to spins in contact with the front. In each window of mean advance the front is recorded
at the configuration that needs the largest field (the pinned one). Heights: outermost reversed site of each column. S(q)~q^-(dw+2 zeta)."""
import sys, time, json
from bark_nd import *
@nb.njit(cache=True)
def grow(L,d,W,p,h,nwin,x0,x1):
    n=L**d; A=n//L; s=np.zeros(n,np.bool_); f=np.empty(n,np.float32); H=np.empty(n,np.int32); P=np.full(n,-1,np.int32); m=0
    st=np.array([L**(d-1-a) for a in range(d)]); top=np.zeros(A,np.int32); mas=np.zeros(A,np.int32); om=np.zeros((nwin,A),np.int32); out=np.zeros((nwin,A),np.int32); cnt=np.zeros(nwin); best=np.full(nwin,-1e9)
    for i in range(n):
        q=0.
        for a in range(d):
            x=(i//st[a])%L; j=i-st[a] if x>0 else i+(L-1)*st[a]; q+=(p if W[a,i] else 1.)+(p if W[a,j] else 1.)
        f[i]=q-h[i]
    s[:A]=True
    for i in range(A,2*A):
        f[i]-=2*(p if W[0,i-A] else 1.); k=m; m+=1; H[k]=i; P[i]=k
        while k>0 and f[H[(k-1)//2]]>f[i]: H[k]=H[(k-1)//2]; P[H[k]]=k; k=(k-1)//2
        H[k]=i; P[i]=k
    t=0
    while m>0:
        i=H[0]; adv=t/A
        if adv>=x1: break
        if adv>=x0:
            w=int((adv-x0)/(x1-x0)*nwin)
            if f[i]>best[w]: best[w]=f[i]; out[w]=top; om[w]=mas; cnt[w]=t
        x=i//A
        if x>=L-2: return out,om,cnt,best,False
        s[i]=True; t+=1; y=i%A
        mas[y]+=1
        if x>top[y]: top[y]=x
        m-=1
        if m>0:
            z=H[m]; k=0
            while True:
                c=2*k+1
                if c>=m: break
                if c+1<m and f[H[c+1]]<f[H[c]]: c+=1
                if f[H[c]]>=f[z]: break
                H[k]=H[c]; P[H[k]]=k; k=c
            H[k]=z; P[z]=k
        for a in range(d):
            x=(i//st[a])%L
            for g in range(2):
                if a==0 and ((g==0 and x==L-1) or (g==1 and x==0)): continue
                if g==0: j=i+st[a] if x<L-1 else i-(L-1)*st[a]; J=p if W[a,i] else 1.
                else: j=i-st[a] if x>0 else i+(L-1)*st[a]; J=p if W[a,j] else 1.
                if s[j]: continue
                f[j]-=2*J
                if P[j]<0: P[j]=m; m+=1
                k=P[j]
                while k>0 and f[H[(k-1)//2]]>f[j]: H[k]=H[(k-1)//2]; P[H[k]]=k; k=(k-1)//2
                H[k]=j; P[j]=k
    return out,om,cnt,best,True
def sq(h,d,L):
    if d==2: F=np.abs(np.fft.rfft(h-h.mean()))**2/L; return F[1:]
    g=h.reshape(L,L)-h.mean(); F=np.abs(np.fft.fft2(g))**2/L**2; k=np.fft.fftfreq(L)*L; r=np.hypot(*np.meshgrid(k,k)); b=np.rint(r).astype(int).ravel()
    return (np.bincount(b,F.ravel())/np.maximum(np.bincount(b),1))[1:L//2+1]
if __name__=='__main__':
    d,L,ns=map(int,sys.argv[1:4]); sg=.3; t0=time.time(); nw=4
    for ps in map(float,sys.argv[4].split(',')):
        Q=[]; ov=[]; ok=0; wd=[]
        for sd in range(ns):
            lab=(part2 if d==2 else part3)(L,L**d//64,sd+500,2); h=np.random.default_rng(sd+599).normal(0,sg,L**d).astype(np.float32)
            o,om,c,b,good=grow(L,d,walls(lab),ps*sg,h,nw,.2*L,.5*L); ok+=good; v=[(sq(o[w].astype(float),d,L),1-c[w]/o[w].sum()) for w in range(nw) if b[w]>-1e8]
            Q.append(np.mean([x[0] for x in v],0)); ov+=[x[1] for x in v]; wd.append(np.mean([o[w].std() for w in range(nw) if b[w]>-1e8]))
        Q=np.array(Q); q=np.arange(1,Q.shape[1]+1); np.savez_compressed(f'results/rough_d{d}_L{L}_{ps}.npz',Q=Q,overhang=ov,width=wd)
        el=8 if d==2 else 4; r=[]
        for lo,hi in ((2,L//(8*el)),(2,L//(16*el)),(L//(32*el),L//(4*el))):
            m=(q>=lo)&(q<=hi); 
            if m.sum()<3: continue
            z=lambda S:(-np.polyfit(np.log(q[m]),np.log(S.mean(0)[m]),1,w=np.sqrt(1/q[m]) if d==2 else q[m]**.0)[0]-(d-1))/2
            B=np.std([z(Q[np.random.default_rng(i).integers(0,ns,ns)]) for i in range(50)]); r.append(f'q {lo}-{hi}: {z(Q):.2f}({B:.2f})')
        print(d,L,ps,'zeta',r,'unreversed behind front %.3f'%np.mean(ov),'width %.1f(%.1f)'%(np.mean(wd),np.std(wd)/ns**.5),ok,'/',ns,round(time.time()-t0),'s',flush=True)
