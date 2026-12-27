"""Real-space RG on the tree of cuts. Merge the two sides of each cut, last cut first, as block spins with rms magnetisation per area m:
K = kappa*L_cut*m1*m2, t = tanh K, (a m)^2 = (a1 m1)^2+(a2 m2)^2+2 a1 a2 m1 m2 t. Leaves m=1, mean area 1. Threshold: crossing of the median root coupling R*kappa*m^2 between sizes R, 2R."""
import numpy as np, numba as nb, json
@nb.njit(cache=True)
def root(w,h,T,kap,rule,seed):
    """rule 0: side-proportional axis, 1: random axis. kap: array. returns (m^2 at root for each kap, leaves). iterative DFS; same tree for all kap"""
    np.random.seed(seed); n=len(kap); D=400
    W=np.empty(D);H=np.empty(D);t=np.empty(D);st=np.zeros(D,np.int64);cw=np.empty(D);ch=np.empty(D);ct=np.empty(D);Lc=np.empty(D);a1=np.empty(D);m1=np.empty((D,n)); ret=np.ones(n); ra=0.; nl=0
    k=0; W[0]=w;H[0]=h;t[0]=T;st[0]=0
    while k>=0:
        if st[k]==0:
            dt=np.random.exponential(1/(W[k]*H[k]))
            if dt>t[k]: ret=np.ones(n); ra=W[k]*H[k]; nl+=1; k-=1; continue
            pw=W[k]/(W[k]+H[k]) if rule==0 else .5; u=np.random.random(); ct[k]=t[k]-dt; st[k]=1
            if np.random.random()<pw: Lc[k]=H[k]; cw[k]=W[k]*(1-u); ch[k]=H[k]; a,b=W[k]*u,H[k]
            else: Lc[k]=W[k]; cw[k]=W[k]; ch[k]=H[k]*(1-u); a,b=W[k],H[k]*u
            k+=1; W[k]=a;H[k]=b;t[k]=ct[k-1];st[k]=0
        elif st[k]==1:
            a1[k]=ra; m1[k]=ret; st[k]=2; k+=1; W[k]=cw[k-1];H[k]=ch[k-1];t[k]=ct[k-1];st[k]=0
        else:
            A=a1[k]+ra; M=np.empty(n)
            for i in range(n):
                x=a1[k]*m1[k,i]; y=ra*ret[i]; M[i]=np.sqrt(x*x+y*y+2*x*y*np.tanh(kap[i]*Lc[k]*m1[k,i]*ret[i]))/A
            ret=M; ra=A; k-=1
    return ret**2,nl
def grid(kap,R):
    m=np.ones(len(kap)); L=1.
    while L<R:
        for f in (0,1): m=m*np.sqrt((1+np.tanh(kap*L*(1+f)*m*m))/2)
        L*=2
    return m*m
def sq2(kap,n):
    K=kap.copy()
    for _ in range(n): K=2**.5*K*(1+np.tanh(K))/2
    return K
def cross(x,a,b):
    d=b-a; i=np.where((d[:-1]<0)&(d[1:]>=0))[0]; return float(x[i[0]]-d[i[0]]*(x[i[0]+1]-x[i[0]])/(d[i[0]+1]-d[i[0]])) if len(i) else np.nan
if __name__=='__main__':
    kap=np.linspace(.1,1.,181); out={}
    print('self-similar sqrt2 rectangles K*:',cross(kap,np.log(sq2(kap,10)),np.log(sq2(kap,11))),' exact ',np.arctanh(2**.5-1))
    G=[np.log(R*grid(kap,R)) for R in (8,16,32,64,128,256,512)]; print('square grid, balanced tree: kc by pairs',[round(cross(kap,a,b),4) for a,b in zip(G,G[1:])],flush=True)
    for rule,nm in ((0,'side'),(1,'random axis')):
        Rs=(8,16,32,64,128,256); S={}
        for R in Rs:
            ns=max(12,min(3000,6*(256//R)**2)); S[R]=np.log(np.array([root(R,R,1.,kap,rule,1000*R+s)[0] for s in range(ns)])*R)
        for a,b in zip(Rs,Rs[1:]):
            c=cross(kap,np.median(S[a],0),np.median(S[b],0)); g=np.random.default_rng(0); B=[cross(kap,np.median(S[a][g.integers(0,len(S[a]),len(S[a]))],0),np.median(S[b][g.integers(0,len(S[b]),len(S[b]))],0)) for _ in range(100)]; j=np.argmin(abs(kap-c)) if c==c else 0
            sl=lambda z:np.gradient(np.median(z,0),kap)[j]; r=sl(S[b])/sl(S[a]); out[f'{nm}_{a}']=[c,float(np.nanstd(B))]
            print(f'{nm} {a}-{b}: kc {c:.4f}({np.nanstd(B):.4f}) 1/nu {np.log2(r):.2f} spread of ln K at kc (std): {S[a][:,j].std():.2f} {S[b][:,j].std():.2f}',flush=True)
    json.dump(out,open('results/rg_tree.json','w'))
