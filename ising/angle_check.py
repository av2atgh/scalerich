"""Stationarity (wall bonds per domain / l at fixed l=8) and p=0 jump law for the scale-rich rules."""
from bark_power import *
from scipy.stats import ks_2samp
for rule in ('side','sr','angle'):
    o=[]
    for L in (128,256,512,1024): o.append(np.mean([(lambda b:b[2].sum())(bonds(partition(L,(L//8)**2,rule,s)))/(L//8)**2/8 for s in range({128:16,256:8,512:3,1024:1}[L])]))
    S=[];A=[]
    for s in range(3):
        lab=partition(512,1024,rule,s); a=np.bincount(lab.ravel()); Jr,Jd=couple(lab,0.); S.append(jumps(order(512,Jr,Jd,np.random.default_rng(s).normal(0,.3,512*512))[0],0,0,1)); A.append(a)
    S=np.concatenate(S);A=np.concatenate(A); big=S[S>=16]
    print(rule,'wall bonds/domain/l, L=128..1024:',np.round(o,3),'| <a2>/<a>2 %.2f'%(np.mean(A**2.)/A.mean()**2),'| p=0 jumps S>=16: KS vs areas %.3f'%ks_2samp(big,A[A>=16]).statistic,len(big),(A>=16).sum(),flush=True)
