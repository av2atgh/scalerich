"""Seed bootstrap of the data exponents (added after seeing t3b; descriptive, not a registered test)."""
import numpy as np,json
src=open('t3_analyse.py').read().split('rng=')[0]; exec(src)
rng=np.random.default_rng(5)
def load(fs):
    R=[];c=None
    for f in fs: d=json.load(open(f));c=d['cap'];R+=d['runs']
    return c,R
def curves(R,nmax,grid):
    N=[];D=[]
    for r in R:
        a=np.array(r);k=np.searchsorted(a[:,1],grid,side='right');N.append(k);D.append(np.r_[0,np.cumsum(1-2*a[:,0])][k])
    return np.array(N,float),np.array(D,float)
for name,fs in (('cap30 first 60',['t3_512']),('cap30 new 240',['t3b_512']),('cap30 all 300 (post hoc)',['t3_512','t3b_512']),('cap94 first 60',['t3_1536']),('cap94 new 240',['t3b_1536']),('cap94 all 300 (post hoc)',['t3_1536','t3b_1536']),('cap190 first 60',['t3_3072'])):
    c,R=load(['out/%s.json'%f for f in fs]);nmax=min(r[-1][1] for r in R);grid=np.geomspace(nmax/64,nmax,97);x=grid/c
    N,D=curves(R,nmax,grid);m=len(R);B=[]
    for _ in range(2000):
        i=rng.integers(0,m,m);B.append((expo(N[i].var(0,ddof=1),x),expo(D[i].var(0,ddof=1),x)))
    B=np.array(B);q=np.percentile(B,[2.5,97.5],axis=0)
    print('%-26s n=%d  N %.2f [%.2f,%.2f]  D %.2f [%.2f,%.2f]  meanD/sd %.1f'%(name,m,expo(N.var(0,ddof=1),x),*q[:,0],expo(D.var(0,ddof=1),x),*q[:,1],D[:,-1].mean()/(D[:,-1].std()/np.sqrt(m))))
    # exponents over two earlier windows: local slope between consecutive factor-4 windows
    V=D.var(0,ddof=1)/x;L=np.log(x/x[-1])/np.log(4);w=[V[(L<=-j)&(L>-j-1)].mean() if j else V[L>-1].mean() for j in (2,1,0)]
    print('    local D exponents between windows:',[round(1+np.log(w[k+1]/w[k])/np.log(4),2) for k in (0,1)])
