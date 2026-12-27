"""Mean-field and Bethe estimates of kappa_c on the contact graph; stdout -> results/mf_network.txt"""
import sys; sys.path.insert(0,'.')
import numpy as np, scipy.sparse as sp
from scipy.sparse.linalg import eigsh
from scipy.optimize import brentq
from fss import superspin
def graph(R,seed,kind):
    n,I,J,g,w,cs=superspin(R,kind,seed); k=I!=J; I,J,g=I[k].astype(int),J[k].astype(int),g[k]
    A=sp.coo_matrix((np.r_[g,g],(np.r_[I,J],np.r_[J,I])),shape=(n,n)).tocsr(); A.sum_duplicates(); return n,A,w*n
def bethe(n,A):
    C=sp.triu(A).tocoo(); I,J,g=C.row,C.col,C.data
    def lo(x):
        t=np.tanh(x*g); d=t*t/(1-t*t); o=-t/(1-t*t); D=1+np.bincount(I,d,n)+np.bincount(J,d,n)
        H=sp.coo_matrix((np.r_[o,o,D],(np.r_[I,J,np.arange(n)],np.r_[J,I,np.arange(n)])),shape=(n,n)).tocsr(); return eigsh(H,1,which='SA',return_eigenvectors=False,tol=1e-5)[0]
    return brentq(lo,.12,.5,xtol=1e-4)
for kind in ('pure','side'):
    for R,ns in ((16,8),(32,6),(64,3)):
        Z=[]
        for s in range(ns if kind=='side' else 1):
            n,A,a=graph(R,s,kind); P=np.asarray(A.sum(1)).ravel(); k=np.diff(A.indptr); v,V=eigsh(A,1,which='LA'); ipr=(V[:,0]**4).sum()*n
            B=sp.diags(a**-.5)@A@sp.diags(a**-.5); vb,Vb=eigsh(B,1,which='LA'); Z.append([1/v[0],P.mean()/(P**2).mean(),bethe(n,A),k.mean(),(k**2).mean()/k.mean(),k.max(),P.mean(),(P**2).mean()/P.mean(),ipr,vb[0],(Vb[:,0]**4).sum()*n,np.corrcoef(k,P)[0,1]])
        z=np.mean(Z,0); print(kind,R,'kc: MF eigen %.3f  MF annealed <P>/<P2> %.3f  Bethe %.3f | <k> %.2f <k2>/<k> %.2f kmax %.0f <P> %.2f <P2>/<P> %.2f IPR*n %.1f | T>T1: top eig l/sqrt(aa) %.1f IPR*n %.0f | corr(k,P) %.2f'%tuple(z),flush=True)
