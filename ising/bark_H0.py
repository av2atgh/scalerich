"""Zero-field domain switching rates against domain short side, T below and above T2 (l=16, c=1); 3 partitions."""
from bark_T import *
from model import *
L=256; N=256; nt=6000; K={1.2:[],1.9:[]}; w=[]
for sd in (1,2,3):
    lab=partition(L,N,'side',sd); I,J,W=bonds(lab); n=L*L; Jd=np.where(W[:n],1/16,1.).reshape(L,L); Jr=np.where(W[n:],1/16,1.).reshape(L,L); a=np.bincount(lab.ravel()).astype(float)
    w+= [min(np.ptp(np.where((lab==c).any(1))[0]),np.ptp(np.where((lab==c).any(0))[0]))+1 for c in range(N)]
    for T in K: t,c,m=dyn(L,Jr,Jd,lab,N,a,T,0.,0.,nt,.5*(1-np.sinh(2/T)**-4)**.125,sd); K[T]+=np.bincount(c,minlength=N).tolist()
np.savez('results/bark_H0.npz',w=np.array(w),nt=nt,**{f'k{T}':np.array(v) for T,v in K.items()})
