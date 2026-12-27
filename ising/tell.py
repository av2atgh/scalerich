"""Data of the figure on what to measure. tell.py d kind : weak share of boundaries and share of small jumps against p/sigma; tell.py rep kind : return of boundaries and signal between cycles (2D)"""
import sys,json
from spectra import *
m_,kind=sys.argv[1:3]; out={}
V_=lambda W,sd: W if kind=='side' else scatter(W,np.random.default_rng(sd+5000))
if m_ in '23':
    d=int(m_); L,ns,k=(1024,4,1e-5) if d==2 else (96,6,3e-5)
    WW=[V_(walls(lab_(d,L,'side',sd)),sd) for sd in range(ns)]
    for x in (.1,.3,.5,.75,1,1.5,2,3):
        R=[]
        for sd,V in enumerate(WW):
            o,s=lab_j(d,L,V,.3*x,np.random.default_rng(sd+99).normal(0,.3,L**d).astype(np.float32),k); b=bnd(o,L,d); w=V.astype(bool); R.append([w[b].mean(),(s<16).mean(),w.mean()])
        out[x]=[np.mean(R,0).tolist(),(np.std(R,0,ddof=1)/ns**.5).tolist()]; print(kind,d,x,np.round(out[x],3).tolist(),flush=True)
else:
    d,L,k,nb,ns=2,256,1e-4,1024,24; WW=[V_(walls(lab_(d,L,'side',sd)),sd) for sd in range(ns)]
    for x in (.3,2):
        for new in (1e-6,1e-5,1e-4,1e-3,1e-2,1e-1,1):
            R=[]
            for sd,V in enumerate(WW):
                g=np.random.default_rng(sd+99); f0=g.normal(0,1,L*L); h=[(.3*((1-new)**.5*f0+new**.5*g.normal(0,1,L*L))).astype(np.float32) for _ in (0,1)]
                A=[signal(L,d,V,.3*x,z,k) for z in h]; a,b=A[0][1:]; u,v=[sig(z[0],a,b,nb) for z in A]; B=[bnd(lab_j(d,L,V,.3*x,z,k)[0],L,d) for z in h]; R.append([(B[0]&B[1]).sum()/B[0].sum(),np.corrcoef(u,v)[0,1]])
            out[f'{x}:{new}']=[np.mean(R,0).tolist(),(np.std(R,0,ddof=1)/ns**.5).tolist()]; print(kind,x,new,np.round(out[f'{x}:{new}'],3).tolist(),flush=True)
json.dump(out,open(f'results/tell_{m_}_{kind}.json','w'))
