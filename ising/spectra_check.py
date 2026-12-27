"""Positive control: correlation of the signal and of the jump boundaries between cycles against the renewed share of the random field (2D, L=256)"""
import sys
from spectra import *
kind=sys.argv[1]; L=256; d=2; k=1e-4; nb=1024; ns=24
for p in (.09,.3,.6):
    for new in (0,1e-6,1e-4,1e-3,1e-2,1e-1,1):
        R=[]
        for sd in range(ns):
            W=walls(lab_(d,L,'side',sd)); V=W if kind=='side' else scatter(W,np.random.default_rng(sd+5000)); g=np.random.default_rng(sd+99); f0=g.normal(0,1,L*L); h=[(.3*((1-new)**.5*f0+new**.5*g.normal(0,1,L*L))).astype(np.float32) for _ in (0,1)]
            A=[signal(L,d,V,p,x,k) for x in h]; a,b=A[0][1:]; x,y=[sig(z[0],a,b,nb) for z in A]; B=[bnd(lab_j(d,L,V,p,x_,k)[0],L,d) for x_ in h]; x2,y2=[z.reshape(-1,16).sum(1) for z in (x,y)]
            R.append([np.corrcoef(x,y)[0,1],np.corrcoef(x2,y2)[0,1],(B[0]&B[1]).sum()/B[0].sum()])
        print(f'{kind:7s} p/s={p/.3:.1f} renewed {new:g}: signal r {np.mean(R,0)[0]:.2f}, 16x coarser {np.mean(R,0)[1]:.2f}, boundaries {np.mean(R,0)[2]:.2f}',flush=True)
