"""Glass test at T>0 on the cells of a recursive partition, d=2 or 3, periodic. E = sum over contacts A_ij e_ij s_i s_j, A = contact length (2D) or area (3D), mean cell volume 1.
sign af: e=1; random: e=+-1 on the same cells. Two replicas with parallel tempering; overlap Binder ratio g and xi/R (second moment, cell centres).
usage: sg.py d R sign samples log2(sweeps) Tmin Tmax nT seed0"""
import sys, json, time, numpy as np, numba as nb
def cells(d,R,seed):
    g=np.random.default_rng(seed); st=[(np.zeros(d),np.full(d,float(R)),1.)]; out=[]
    while st:
        a,b,t=st.pop(); w=b-a; t-=g.exponential(1/w.prod())
        if t<0: out.append((a,b)); continue
        k=g.choice(d,p=(1/w)**0*(w/w.sum())); c=a[k]+g.random()*w[k]; m=b.copy(); m[k]=c; n=a.copy(); n[k]=c; st+=[(a,m,t),(n,b,t)]
    return np.array([x[0] for x in out]),np.array([x[1] for x in out])
def contacts(A,B,R):
    d=A.shape[1]; J={}
    for k in range(d):
        o=[c for c in range(d) if c!=k]; hi=np.where(B[:,k]==R,0.,B[:,k]); lo=A[:,k]
        for x in np.unique(hi):
            p=np.where(hi==x)[0]; q=np.where(lo==x)[0]; v=np.ones((len(p),len(q)))
            for c in o: v*=np.clip(np.minimum(B[p,c][:,None],B[q,c][None])-np.maximum(A[p,c][:,None],A[q,c][None]),0,None)
            for i,j in zip(*np.nonzero(v)):
                a,b=int(p[i]),int(q[j])
                if a!=b: u=(min(a,b),max(a,b)); J[u]=J.get(u,0.)+v[i,j]
    return J
@nb.njit(cache=True)
def pt(ptr,nbr,J,n,T,nsw,cs,sn,seed):
    np.random.seed(seed); nT=len(T); s=np.where(np.random.random((2,nT,n))<.5,1.,-1.); f=np.zeros((2,nT,n)); E=np.zeros((2,nT)); nb_=int(np.log2(nsw)); d=cs.shape[0]
    out=np.zeros((nb_+1,nT,4)); cnt=np.zeros(nb_+1); acc=np.zeros(nT-1)
    for r in range(2):
        for t in range(nT):
            for i in range(n):
                for k in range(ptr[i],ptr[i+1]): f[r,t,i]+=J[k]*s[r,t,nbr[k]]
                E[r,t]+=.5*s[r,t,i]*f[r,t,i]
    ix=np.empty((2,nT),np.int64); ix[0]=np.arange(nT); ix[1]=np.arange(nT)
    for sw in range(1,nsw+1):
        for r in range(2):
            for t in range(nT):
                c=ix[r,t]; b=1/T[t]
                for i in range(n):
                    dE=-2*s[r,c,i]*f[r,c,i]
                    if dE<=0 or np.random.random()<np.exp(-b*dE):
                        s[r,c,i]=-s[r,c,i]; E[r,c]+=dE
                        for k in range(ptr[i],ptr[i+1]): f[r,c,nbr[k]]+=2*J[k]*s[r,c,i]
            for t in range(nT-1):
                x=(1/T[t]-1/T[t+1])*(E[r,ix[r,t]]-E[r,ix[r,t+1]])
                if x>=0 or np.random.random()<np.exp(x): q=ix[r,t]; ix[r,t]=ix[r,t+1]; ix[r,t+1]=q; acc[t]+=.5
        l=int(np.log2(sw)); l=min(l,nb_-1) if sw<nsw else nb_-1
        if sw%4==0 or l<6:
            cnt[l]+=1
            for t in range(nT):
                q=0.; re=np.zeros(d); im=np.zeros(d); a=s[0,ix[0,t]]; b_=s[1,ix[1,t]]
                for i in range(n):
                    v=a[i]*b_[i]/n; q+=v
                    for k in range(d): re[k]+=v*cs[k,i]; im[k]+=v*sn[k,i]
                out[l,t,0]+=q*q; out[l,t,1]+=q**4; out[l,t,2]+=((re**2).sum()+(im**2).sum())/d; out[l,t,3]+=(E[0,ix[0,t]]+E[1,ix[1,t]])/2/n
    for l in range(nb_):
        if cnt[l]>0: out[l]/=cnt[l]
    return out[:nb_],acc/nsw
def sample(d,R,sign,seed,T,nsw):
    A,B=cells(d,R,seed); C=contacts(A,B,R); n=len(A); K=np.array(list(C)); w=np.array(list(C.values()))
    if sign=='random': w=w*np.random.default_rng(seed+10**6).choice([-1,1],len(w))
    src=np.r_[K[:,0],K[:,1]]; o=np.argsort(src,kind='stable'); ptr=np.r_[0,np.cumsum(np.bincount(src,minlength=n))]; ph=2*np.pi/R*((A+B)/2).T
    out,acc=pt(ptr,np.r_[K[:,1],K[:,0]][o],np.r_[w,w][o],n,T,nsw,np.cos(ph),np.sin(ph),seed); return out,acc,n,2*len(K)/n,(2*(w**2).sum()/n)**.5
if __name__=='__main__':
    d,R=int(sys.argv[1]),float(sys.argv[2]); sign=sys.argv[3]; ns,l2=int(sys.argv[4]),int(sys.argv[5]); T=np.geomspace(float(sys.argv[6]),float(sys.argv[7]),int(sys.argv[8])); s0=int(sys.argv[9]); t0=time.time(); O=[];N=[];ac=[]
    for k in range(ns): o,a,n,z,j=sample(d,R,sign,s0+k,T,2**l2); O.append(o[-3:]); N.append(n); ac.append(a)
    O=np.array(O); np.savez_compressed(f'results/sg_d{d}_R{R:g}_{sign}_{s0}.npz',O=O,T=T,N=N,l2=l2); m=O.mean(0); g=.5*(3-m[:,:,1]/m[:,:,0]**2); xi=np.sqrt(np.maximum(m[:,:,0]/m[:,:,2]-1,0))/(2*np.sin(np.pi/R))/R
    print(f'd{d} R{R:g} {sign} N={np.mean(N):.0f} z={z:.1f} rmsJ={j:.2f} swap acc min {np.mean(ac,0).min():.2f} {time.time()-t0:.0f}s\n  T  ',*(f'{x:5.2f}' for x in T)); [print('  '+nm,*(f'{x:5.2f}' for x in v)) for nm,v in (('g  ',g[-1]),('g/2',g[-2]),('xi ',xi[-1]),('x/2',xi[-2]))]
