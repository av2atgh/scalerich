"""Full spin Monte Carlo at c = p*l fixed.  scan.py rule c l cells seeds sweeps T1,T2,..."""
import numpy as np, sys, json
from model import *
rule=sys.argv[1]; c=float(sys.argv[2]); l,N,seeds,ns=map(int,sys.argv[3:7]); Ts=np.array([float(x) for x in sys.argv[7].split(',')])
L=int(round(l*N**.5)); A=np.zeros((seeds,len(Ts),6))
for sd in range(seeds):
    lab=partition(L,N,rule,sd); I,J,W=bonds(lab); Jb=np.where(W,c/l,1.); s=np.ones(L*L,np.int8)
    for a in range(len(Ts)): A[sd,a]=sw(L*L,I,J,Jb,1/Ts[a],lab.ravel(),N,s,ns//5,ns,sd*1000+a)
np.savez(f'results/scan_{rule}_c{c}_l{l}_N{N}.npz',T=Ts,A=A)
m=A.mean(0); U=1-m[:,3]/3/m[:,2]**2; C=((A[:,:,1]-A[:,:,0]**2)*L*L/Ts**2).mean(0)
print(f'{rule} c={c} l={l} N={N} L={L}\n T ',*[f'{x:6.2f}' for x in Ts],'\n U ',*[f'{x:6.3f}' for x in U],'\n C ',*[f'{x:6.2f}' for x in C],'\n q ',*[f'{x:6.3f}' for x in m[:,4]],'\n|m|',*[f'{x:6.3f}' for x in m[:,5]],flush=True)
