"""FSS of the full spin model at fixed l and p: runfull.py l p R samples sweeps T1,T2,T3 -> results/ss_fullL{l}_{R}.npz (x = 1/T)"""
import sys, time
from fss import *
l=int(sys.argv[1]); p=float(sys.argv[2]); R,S,ns=map(int,sys.argv[3:6]); xs=1/np.array([float(v) for v in sys.argv[6].split(',')]); A=np.zeros((len(xs),S,11)); t=time.time()
for sd in range(S):
    n,I,J,g,w,cs=full(R,l,p,'side',sd+10**5*R); s=np.ones(n,np.int8)
    for a in range(len(xs)): A[a,sd]=mc(n,I,J,g,xs[a],w,cs,s,max(80,ns//7),ns,sd*100+a+1)
np.savez(f'results/ss_full{l}_{R}.npz',x=xs,A=A,R=R,n=n)
print('full',l,p,R,f'{time.time()-t:.0f}s',' | '.join(f'{1/x:.3f}: U={o[0]:.4f} xi/L={o[1]:.4f}' for x,o in zip(xs,[observables(A[a],R) for a in range(len(xs))])),flush=True)
