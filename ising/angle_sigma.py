"""Scale-rich rule, p=0: jumps per domain and KS distance to the areas against sigma."""
from bark_power import *
from scipy.stats import ks_2samp
labs=[partition(1024,1024,'angle',s) for s in range(3)]; o={}
for sg in (.03,.1,.2,.3):
    S=np.concatenate([jumps(order(1024,*couple(l,0.),np.random.default_rng(i).normal(0,sg,1024**2))[0],0,0,1) for i,l in enumerate(labs)]); A=np.concatenate([np.bincount(l.ravel()) for l in labs]); S=S[S>=16]; A=A[A>=16]
    print('sigma',sg,'jumps/domain %.2f'%(len(S)/len(A)),'KS %.3f'%ks_2samp(S,A).statistic,flush=True); o[sg]=S
np.savez('results/angle_p0.npz',A=A,**{f's{k}':v for k,v in o.items()})
