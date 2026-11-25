import numpy as np,sys,json
AC=4046.8564224; MI=1609.344; rng=np.random.default_rng(7)
def load(n):
    d=np.load(f'data/{n}.npz')['d']; A,w,h,q,t,x,y,nr=d.T; ac=w*h/AC
    k=(q>=.95)&(ac>=1)&(ac<=160)&(h>0); return d,dict(w=w[k],h=h[k],x=x[k],y=y[k],t=t[k],ac=A[k]/AC)
def phs(l): return np.exp(2j*np.pi*np.log2(l/MI))
K=np.arange(2,8.01,1.)   # window [k,k+2), k=log2(640/A): A from 160 down to 1 acre
def coh(w,h,k0):
    kk=np.log2(640*AC/(w*h)); s=(kk>=k0)&(kk<k0+2)
    if s.sum()<50: return np.nan,np.nan,s.sum()
    return abs(np.mean(np.r_[phs(w[s]),phs(h[s])])),abs(np.mean(np.exp(2j*np.pi*np.log2(w[s]*h[s]/MI**2)))),s.sum()
def curves(D,win=K): return np.array([coh(D['w'],D['h'],k) for k in win])
def boots(D,n=500):
    b=np.floor(D['x']/MI).astype(int)*100000+np.floor(D['y']/MI).astype(int); u,inv=np.unique(b,return_inverse=True); idx=np.argsort(inv,kind='stable'); st=np.searchsorted(inv[idx],np.arange(len(u)+1)); out=[]
    for _ in range(n):
        p=rng.integers(0,len(u),len(u)); ii=np.concatenate([idx[st[j]:st[j+1]] for j in p]); out.append(curves({q:D[q][ii] for q in ('w','h')})[:,:2])
    return np.array(out)
def floor(D,n=200): return np.array([curves(dict(w=D['w']*2**rng.uniform(-.5,.5,len(D['w'])),h=D['h']*2**rng.uniform(-.5,.5,len(D['w']))))[:,:2] for _ in range(n)])
def slope(c): # decay rate of ln C per unit k
    x=K+1; return [-np.polyfit(x[np.isfinite(c[:,j])],np.log(c[np.isfinite(c[:,j]),j]),1)[0] for j in (0,1)]
if __name__=='__main__':
    for n in sys.argv[1:]:
        d,D=load(n); C=curves(D); B=boots(D); F=floor(D)
        print(n,'parcels',len(d),'rectangular 1-160 ac',len(D['w']),' rectangle share among 1-160 ac %.2f'%(len(D['w'])/np.sum((d[:,0]/AC>=1)&(d[:,0]/AC<=160))))
        print('  A range (ac)      n     C_side [95%]          C_area [95%]        C_side^2  floor95 side/area')
        for i,k in enumerate(K):
            lo,hi=np.nanpercentile(B[:,i],[2.5,97.5],axis=0); fl=np.nanpercentile(F[:,i],95,axis=0)
            print('  %6.2f-%6.2f %7d  %.3f [%.3f,%.3f]   %.3f [%.3f,%.3f]   %.3f   %.3f/%.3f'%(640/2**(k+2),640/2**k,C[i,2],C[i,0],lo[0],hi[0],C[i,1],lo[1],hi[1],C[i,0]**2,fl[0],fl[1]))
        s=slope(C); sb=np.array([slope(b) for b in B]); r=sb[:,1]/sb[:,0]; print('  decay rates side %.3f area %.3f ratio %.2f  95%% [%.2f, %.2f]'%(s[0],s[1],s[1]/s[0],*np.percentile(r,[2.5,97.5])))
        h,e=np.histogram(np.log2(D['ac']),bins=np.arange(0,7.6,.1)); top=np.argsort(-h)[:10]; print('  top area bins (acres):',[(round(2**(e[i]+.05),2),int(h[i])) for i in sorted(top)])
