"""Bucket k-d tree (median of the first 2t+1 points, longest side of the box) fed REAL points: centroids of WI parcels (6 counties pooled, each rescaled separately to one county box per run)
in random order; control uniform points, same n. Variance over insertion orders of N (splits) and D (orientations)."""
import numpy as np,json,time
P={}
for c in ('MONROE','WASHINGTON','SHEBOYGAN','GRANT','MARQUETTE','JUNEAU'):
    d=np.load('parcels/data/WI_%s.npz'%c)['d'];P[c]=d[:,5:7]
def run(X,t,rng,ns):
    n=len(X);X=X[rng.permutation(n)]+rng.normal(0,.01,(n,2)); lo=X.min(0);hi=X.max(0)
    st=[(np.arange(n),lo[0],hi[0],lo[1],hi[1])];ev=[];ax_=[];fr=[]
    while st:
        idx,a,b,c,d=st.pop()
        if len(idx)<=2*t: continue
        j=0 if (b-a)>=(d-c) else 1; first=idx[:2*t+1]; m=np.partition(X[first,j],t)[t]
        ev.append(idx[2*t]+1); ax_.append(1 if j==0 else -1); left=X[idx,j]<m; right=X[idx,j]>m
        fr.append(left.sum()/len(idx))
        L=(a,m,c,d) if j==0 else (a,b,c,m); R=(m,b,c,d) if j==0 else (a,b,m,d)
        st.append((idx[left],)+L); st.append((idx[right],)+R)
    ev=np.array(ev);o=np.argsort(ev);k=np.searchsorted(ev[o],ns,side='right');cs=np.r_[0,np.cumsum(np.array(ax_)[o])]
    return k,cs[k],fr
if __name__=='__main__':
    out={};n0=39000
    for t in (10,29,44,99):
        for src in ('real','uniform'):
            rng=np.random.default_rng(t);ns=np.unique(np.geomspace(4*t,n0,60).astype(int));Ns=[];Ds=[];F=[]
            t0=time.time()
            for rep in range(240):
                if src=='real': Q=P[['WASHINGTON','SHEBOYGAN','GRANT'][rep%3]]; Q=Q[rng.permutation(len(Q))[:n0]]
                else: Q=rng.random((n0,2))*[1.,1/2**.5]
                k,s,f=run(Q,t,rng,ns);Ns.append(k);Ds.append(s);F+=f[:200]
            Ns=np.array(Ns,float);Ds=np.array(Ds,float)
            if src=='real': # remove county means
                g=np.arange(240)%3
                vN=np.mean([Ns[g==i].var(0,ddof=1) for i in range(3)],0);vD=np.mean([Ds[g==i].var(0,ddof=1) for i in range(3)],0)
            else: vN=Ns.var(0,ddof=1);vD=Ds.var(0,ddof=1)
            x=ns/(t+1); hi=x>x[-1]/4; lo=(x<=x[-1]/4)&(x>x[-1]/16)
            print(src,'t=%d'%t,'splits %.0f'%Ns[:,-1].mean(),'Var N/x late %.4f mid %.4f | Var D/x late %.3f mid %.3f (growth x%.2f per factor 4; noise-only would be 1)'%((vN/x)[hi].mean(),(vN/x)[lo].mean(),(vD/x)[hi].mean(),(vD/x)[lo].mean(),(vD/x)[hi].mean()/(vD/x)[lo].mean()),'| rms split mass %.4f (Beta %.4f)'%(np.sqrt(np.mean((np.array(F)-.5)**2)),1/(2*np.sqrt(2*(t+1)+1))),'%.0fs'%(time.time()-t0),flush=True)
