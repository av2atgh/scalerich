"""Variance of wall-bond density in windows of side r (fixed l): r^-2 = uncorrelated, slower = long-range correlated."""
import json
from model import *
l=8; R=128; L=R*l; rs=(16,32,64,128,256)
out={'r':rs}
for rule in ('side','sr'):
    V=[]
    for sd in range(16):
        I,J,W=bonds(partition(L,R*R,rule,sd)); d=W[:L*L].reshape(L,L)+1.*W[L*L:].reshape(L,L)
        V.append([d.reshape(L//r,r,L//r,r).mean((1,3)).var() for r in rs])
    V=np.mean(V,0); out[rule]=V.tolist(); print(rule,'var*r^2:',(V*np.array(rs)**2).round(2),' local exponents a:',(-np.diff(np.log(V))/np.log(2)).round(2))
json.dump(out,open('results/wallcorr.json','w'))
