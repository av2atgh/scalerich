"""Balanced (centroid, perp to major axis): amplitudes at the side (pi/ln2) and area (2pi/ln2) frequencies; angle jitter 0.02 as in beyond/divisions.py."""
import numpy as np, numba as nb, inspect, poly, json
src=inspect.getsource(poly.grow)
m=16;kk=18;nbin=m*kk;dl=np.log(2)/m;lx=np.arange(nbin+1)*dl;x=np.exp(lx);out={}
for lab,rep in (('first cut random, no jitter',"if rule==1 and A<0.9: th="),('jitter 0.02, first cut random',"if rule==1 and A<0.9: th=0.02*np.random.standard_normal()+")):
    ns={'np':np,'nb':nb};exec(src.replace("if rule==1: th=",rep),ns);g=ns['grow'];fr=np.zeros(10);n=600
    R=np.array([np.cumsum(g(1,x[-1]*(1+1e-9),dl,nbin,s+1,fr)[0]) for s in range(n)])
    y=R/x; ks=np.arange(6,kk-1,2); print(lab)
    for nm,om in (('side pi/ln2',np.pi/np.log(2)),('area 2pi/ln2',2*np.pi/np.log(2))):
        # two-octave windows, linear detrend via both harmonics
        H=np.array([np.mean((y[:,k*m:(k+2)*m]-y[:,k*m:(k+2)*m].mean(1,keepdims=True))*np.exp(-1j*om*lx[k*m:(k+2)*m]),axis=1) for k in ks])
        fl=H-H.mean(1,keepdims=True)
        for q,Z in (('total',H),('tree-to-tree',fl)):
            A=np.sqrt(np.mean(abs(Z)**2,axis=1)); s=np.polyfit(ks[-3:]*np.log(2),np.log(A[-3:]),1)[0]+1
            print('  ',nm,q,'amp/x',np.array2string(A,precision=5),'Re rho(last 3)=%.4f'%s)
    v=R.var(0,ddof=1); print('  sd(N)/x last octaves',np.sqrt([np.mean((v/x**2)[k*m:(k+1)*m]) for k in range(8,kk,2)]).round(5))
