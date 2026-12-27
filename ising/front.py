"""Box-counting dimension of the wall between the largest reversed and largest unreversed clusters at 1/2 reversed: front.py p/sigma rule samples"""
import sys
from bark_power import *
from scipy import ndimage as nd
L=2048; sg=.3; rule=sys.argv[2]
def big(m):
    l,n=nd.label(m); return l==np.bincount(l.ravel())[1:].argmax()+1
for ps in map(float,sys.argv[1].split(',')):
    D=[];C=[]
    for sd in range(int(sys.argv[3])):
        Jr,Jd=couple(partition(L,L*L//64,rule,sd),ps*sg); q=order(L,Jr,Jd,np.random.default_rng(sd+9).normal(0,sg,L*L))[1]
        r=np.zeros(L*L,bool); r[q[:L*L//2]]=1; r=r.reshape(L,L); A=big(r); B=big(~r); w=A&nd.binary_dilation(big(~A))   # external wall of the largest reversed cluster
        N=[w.reshape(L//b,b,L//b,b).any((1,3)).sum() for b in (8,16,32,64,128,256)]; D.append(-np.diff(np.log2(N))); C.append(A.sum()/r.sum())
    D=np.array(D); print(rule,'p/s',ps,'local D, b=8..256:',D.mean(0).round(2),'+-',(D.std(0)/len(D)**.5).round(2),'largest cluster share %.2f'%np.mean(C),flush=True)
