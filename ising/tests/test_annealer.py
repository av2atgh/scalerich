"""Offline checks of annealer.py: the submitted problem, read back, is the intended magnet."""
import sys, os, numpy as np, itertools
sys.path.insert(0,os.path.join(os.path.dirname(__file__),'..'))
import annealer as A
nodes,edges,prop=A.fake_chip(); L=32; emb=A.embed(nodes,edges,'zephyr',[12,4],L)
def direct(L,weak,p,e,H):
    """independent lattice code: flip up while the local field is positive, starting all down"""
    s=-np.ones((L,L)); K={}
    for (a,b),w in zip(A.bonds(L),weak): K.setdefault(a,[]).append((b,p if w else 1.)); K.setdefault(b,[]).append((a,p if w else 1.))
    todo=list(K)
    while todo:
        a=todo.pop()
        if s[a]<0 and sum(j*s[b] for b,j in K[a])+H*(1+e[a])>0: s[a]=1; todo+=[b for b,_ in K[a]]
    return s
n=part=bad=0
for kind,seed,H in [(k,s,H) for k,F in (('side',(1.68,1.72,1.76,1.8)),('scatter',(1.08,1.12,1.16,1.2))) for s in range(4) for H in F]:
    w=A.layout(L,64,kind,seed); e=A.disorder(L,.1,.3,seed); d=direct(L,w,.1,e,H); h,J,par=A.problem(emb,L,w,.1,e,H,.5,reads=1)
    im=A.images(A.OfflineSampler(nodes,edges,prop,off=False).sample_ising(h,J,**par),emb,L)[0]; assert (im==d).all(),(kind,seed,H); n+=1; part+=.1<(d>0).mean()<.9
    bad+=(A.images(A.OfflineSampler(nodes,edges,prop,off=False).sample_ising(h,{k:-v for k,v in J.items()},**par),emb,L)[0]!=d).any()
print(f'chip problem = direct lattice dynamics: {n} cases PASS ({part} partly reversed); flipped J sign detected in {bad}/{n}'); assert part>=6 and bad==n
# energy of the submitted problem = lattice energy
g=np.random.default_rng(0); s=g.choice([-1,1],(L,L)); q={emb[x,y]:s[x,y] for x in range(L) for y in range(L)}
E1=sum(v*q[k] for k,v in h.items())*2+sum(v*q[a]*q[b] for (a,b),v in J.items()); E2=-2*((1+e)*s).sum()-sum((.1 if u else 1)*s[a]*s[b] for (a,b),u in zip(A.bonds(L),w))
assert abs(E1-E2)<1e-9; print('energy PASS')
import copy
def refused(f):
    x=[dict(h),dict(J),copy.deepcopy(par)]; f(x)
    try: A.validate(*x,prop,nodes,edges)
    except ValueError: return True
    return False
q0=next(iter(h)); assert not refused(lambda x:None)
assert refused(lambda x:x[0].update({q0:9.})) and refused(lambda x:x[1].update({(-1,-2):-1.})) and refused(lambda x:x[2].update(auto_scale=True)) and refused(lambda x:x[2]['h_gain_schedule'].__setitem__(-1,(99.,0.)))
print('validation PASS')
from dwave.system.testing import MockDWaveSampler
ms=MockDWaveSampler(nodelist=nodes,edgelist=edges,topology_type='zephyr',topology_shape=[12,4]); r=ms.sample_ising(h,J,**{**par,'num_reads':2}); assert A.images(r,emb,L).shape==(2,L,L); print("accepted by D-Wave's own mock sampler PASS")
