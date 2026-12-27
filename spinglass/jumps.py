"""Barkhausen jumps at T=0 with walls of either sign (pJ, p<0 allowed), any dimension. Same model as ../ising/bark_nd.py: Gaussian field sigma, H raised slowly, demagnetising field delta per reversed spin,
a flip m->m+-1 feels the field at m+-1/2, so every flip lowers the energy; most unstable spin first, but spins may flip back (needed for p<0). A jump = everything between two increases of H."""
import sys, os, heapq, numpy as np, numba as nb
sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','ising'))
from bark_nd import part2, part3, walls
@nb.njit(cache=True)
def _run(nbr,J,h,lab,ncell,delta):
    n,z=nbr.shape; s=-np.ones(n); f=h.copy(); ver=np.zeros(n,np.int64)
    for i in range(n):
        for k in range(z): f[i]-=J[i,k]
    down=[(-f[i],i,0) for i in range(n)]; heapq.heapify(down); up=[(0.,0,-1)]; m=0; H=-1e9
    net=[];gross=[];cells=[];back=[];M=[];field=[]; seen=-np.ones(ncell,np.int64); S=g=c=b=0; t=0
    while m<n:
        while down and (ver[down[0][1]]!=down[0][2] or s[down[0][1]]>0): heapq.heappop(down)
        while up and (up[0][2]<0 or ver[up[0][1]]!=up[0][2] or s[up[0][1]]<0): heapq.heappop(up)
        he=H-delta*m; ud=-down[0][0]+he-delta/2 if down else -1e18; uu=-up[0][0]-he-delta/2 if up else -1e18      # instability of the best down and up spin
        if ud<=1e-9 and uu<=1e-9:
            if g: net.append(S);gross.append(g);cells.append(c);back.append(b);M.append(m);field.append(H)
            H=down[0][0]+delta*(m+.5)+2e-9; S=g=c=b=0; t+=1; continue
        i=down[0][1] if ud>=uu else up[0][1]
        s[i]=-s[i]; d=int(s[i]); m+=d; S+=d; g+=1; b+=d<0; ver[i]+=1
        if seen[lab[i]]!=t: seen[lab[i]]=t; c+=1
        heapq.heappush(down if s[i]<0 else up,(-f[i] if s[i]<0 else f[i],i,ver[i]))
        for k in range(z):
            j=nbr[i,k]; f[j]+=2*J[i,k]*s[i]; ver[j]+=1; heapq.heappush(down if s[j]<0 else up,(-f[j] if s[j]<0 else f[j],j,ver[j]))
    if g: net.append(S);gross.append(g);cells.append(c);back.append(b);M.append(m);field.append(H)
    return np.array(net),np.array(gross),np.array(cells),np.array(back),np.array(M),np.array(field)
def lattice(lab,p):
    """neighbours and couplings, periodic; walls as in ../ising (a cell meeting itself across the box edge has a wall there)"""
    d=lab.ndim; I=np.arange(lab.size).reshape(lab.shape); W=walls(lab); N=[];J=[]
    for k in range(d):
        w=np.where(np.asarray(W[k]).reshape(lab.shape),p,1.)                                # bond from a site to its +k neighbour
        N+=[np.roll(I,1,k).ravel(),np.roll(I,-1,k).ravel()]; J+=[np.roll(w,1,k).ravel(),w.ravel()]
    return np.array(N).T.copy(),np.array(J).T.copy()
def run(lab,p,sigma,delta,seed):
    N,J=lattice(lab,p); h=np.random.default_rng(seed).normal(0,sigma,lab.size); return _run(N,J,h,lab.ravel().astype(np.int64),int(lab.max())+1,float(delta))
def cells(L,a,seed,d=2,kind='side'):
    if kind=='grid': b=round(a**(1/d)); i=np.arange(L)//b; q=L//b; return (i[:,None]*q+i[None,:]) if d==2 else (i[:,None,None]*q+i[None,:,None])*q+i[None,None,:]
    return np.asarray((part2 if d==2 else part3)(L,L**d//a,seed,2)).reshape((L,)*d)
