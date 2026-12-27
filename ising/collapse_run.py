"""Jump sizes at several demagnetising fields: collapse_run.py rule p/sigma samples L -> results/col_*.npz (S in spins, S>=16, per sample)"""
import sys
from bark_power import *
rule=sys.argv[1]; ps=float(sys.argv[2]); ns=int(sys.argv[3]); L=int(sys.argv[4]); N=(L//8)**2; sg=.3; kaps=[3e-7,1e-6,3e-6,1e-5,3e-5]; o={}
for sd in range(ns):
    Jr,Jd=couple(partition(L,N,rule,sd),ps*sg); r=order(L,Jr,Jd,np.random.default_rng(sd+9).normal(0,sg,L*L))[0]
    for k in kaps: S=jumps(r,k); o[f'{k:.0e}_{sd}']=S[S>=16].astype(np.int32)
np.savez_compressed(f'results/col_{rule}_{ps}_{L}.npz',ns=ns,**o); print('done',rule,ps,L)
