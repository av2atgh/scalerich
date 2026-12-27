"""mc() of fss.py against exact enumeration on a random weighted contact graph with 16 superspins"""
import sys; sys.path.insert(0,'.')
from fss import *
import itertools
n,I,J,g,w,cs=superspin(4,'side',3); x=.35; E=np.array(list(itertools.product((-1,1),repeat=n)),float); e=(E[:,I]*E[:,J])@g; P=np.exp(x*(e-e.max())); P/=P.sum(); m=E@w; F=((E*w@cs)**2).sum(1)/2
ex=[(P*m**2).sum(),(P*m**4).sum(),(P*F).sum(),(P*e/n).sum(),(P*(e/n)**2).sum()]
r=np.mean([mc(n,I,J,g,x,w,cs,np.ones(n,np.int8),500,200000,s)[:5] for s in range(4)],0); print('m2 m4 F S S2 exact',np.round(ex,5),'MC',r.round(5),'max rel diff %.1e'%max(abs(r/ex-1)))
