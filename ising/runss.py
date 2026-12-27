"""runss.py kind R samples sweeps x1,x2,...  -> results/ss_kind_R.npz"""
import sys, time, os
OFF=int(os.environ.get('OFFSET',0))   # extra disorder samples: set OFFSET and a tag
from fss import *
kind=sys.argv[1]; R,S,ns=map(int,sys.argv[2:5]); xs=np.array([float(v) for v in sys.argv[5].split(',')]); tag=sys.argv[6] if len(sys.argv)>6 else ''
A=np.zeros((len(xs),S,11)); t=time.time()
for sd in range(S):
    n,I,J,g,w,cs=superspin(R,kind,OFF+sd+10**5*R if kind!='pure' else 0); s=np.ones(n,np.int8)
    for a in range(len(xs))[::-1]: A[a,sd]=mc(n,I,J,g,xs[a],w,cs,s,max(100,ns//8),ns,(OFF+sd)*100+a+1)
np.savez(f'results/ss{tag}_{kind}_{R}.npz',x=xs,A=A,R=R,n=n)
print(kind,R,f'{time.time()-t:.0f}s',' | '.join(f'{x:.4f}: U={o[0]:.4f} xi/L={o[1]:.4f}' for x,o in zip(xs,[observables(A[a],R) for a in range(len(xs))])),flush=True)
