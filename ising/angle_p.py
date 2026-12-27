"""Scale-rich rule, bulk runs (nucleation allowed), fixed p/sigma, different p: largest jump at delta=0, L=1024"""
from bark_nd import *
from model import partition
L=1024; labs=[walls(partition(L,L*L//64,'angle',s)) for s in range(4)]
for ps in (2.,3.):
    for p in (.15,.3,.45,.6,.8):
        m=[jumps(order(L,2,W,p,(np.random.default_rng(i+99).normal(0,p/ps,L*L)).astype(np.float32))[0],0,0,1).max()/L**2 for i,W in enumerate(labs)]; print('p/s',ps,'p',p,'largest jump %.3f(%.3f)'%(np.mean(m),np.std(m)/2),flush=True)
