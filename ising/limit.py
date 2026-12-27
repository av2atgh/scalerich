"""Limit p/sigma -> infinity at fixed delta/sigma, seeded contact-only front (no nucleation), d=2. limit.py L samples p:sigma,..."""
import sys
from bark_nd import *
from flow import ml
from model import partition
@nb.njit(cache=True)
def seeded(L,W,p,h):
    n=L*L; s=np.zeros(n,np.bool_); tch=np.zeros(n,np.bool_); f=np.empty(n)
    for i in range(n):
        x=i//L; y=i%L; q=(p if W[0,i] else 1.)+(p if W[1,i] else 1.)+(p if W[0,((x-1)%L)*L+y] else 1.)+(p if W[1,x*L+(y-1)%L] else 1.); f[i]=(-1e9 if x==0 else q-h[i]+1e4)
    H=np.argsort(f).astype(np.int32); P=np.empty(n,np.int32); req=np.full(n,np.nan); m=n
    for k in range(n): P[H[k]]=k
    for t in range(n):
        i=H[0]
        if t>=L and i//L>=L-1: return req[:t]
        req[t]=f[i]; s[i]=True; m-=1; z=H[m]; k=0
        while True:
            c=2*k+1
            if c>=m: break
            if c+1<m and f[H[c+1]]<f[H[c]]: c+=1
            if f[H[c]]>=f[z]: break
            H[k]=H[c]; P[H[k]]=k; k=c
        H[k]=z; P[z]=k; x=i//L; y=i%L
        for g in range(4):
            if g==0:
                if x==L-1: continue
                j=i+L; J=p if W[0,i] else 1.
            elif g==1:
                if x==0: continue
                j=i-L; J=p if W[0,j] else 1.
            elif g==2: j=x*L+(y+1)%L; J=p if W[1,i] else 1.
            else: j=x*L+(y-1)%L; J=p if W[1,j] else 1.
            if s[j]: continue
            f[j]-=2*J
            if not tch[j]: tch[j]=True; f[j]-=1e4
            k=P[j]
            while k>0 and f[H[(k-1)//2]]>f[j]: H[k]=H[(k-1)//2]; P[H[k]]=k; k=(k-1)//2
            H[k]=j; P[j]=k
    return req
if __name__=='__main__':
    L,ns=map(int,sys.argv[1:3]); rule=sys.argv[4] if len(sys.argv)>4 else 'side'
    for ps in sys.argv[3].split(','):
        p,sg=map(float,ps.split(':')); D=[1e-6,1e-5,1e-4]; R={k:[] for k in D}; F=[]
        for sd in range(ns):
            lab=(np.indices((L,L))//8*np.array([L//8,1])[:,None,None]).sum(0) if rule=='grid' else part2(L,L*L//64,sd,2) if rule=='side' else partition(L,L*L//64,rule,sd)
            r=seeded(L,walls(lab),p,np.random.default_rng(sd+99).normal(0,1,L*L)*sg)[L:]; F.append(len(r)/L**2)
            for k in D:
                e=r/sg+k*np.arange(len(r)); M=np.maximum.accumulate(e); st=np.r_[0,np.where(M[1:]>M[:-1]+1e-12)[0]+1]; z=np.diff(np.r_[st,len(r)]); R[k].append(z[(st>.2*len(r))&(st<.8*len(r))&(z>=16)]/64)
        for k in D:
            S=np.concatenate(R[k]); print(rule,L,'p',p,'sigma',sg,'delta/sigma',k,'n',len(S),'mean %.1f'%S.mean(),'<S2>/<S> %.0f'%(np.mean(S**2)/S.mean()),'slopes 1-4,4-16,16-64,64-256',[round(float(ml(S[(S>=l)&(S<4*l)],l,4*l)),2) for l in (1,4,16,64)],'filled %.2f'%np.mean(F),flush=True)
