"""Collects the index-run numbers for the figure: T1/T2 fits (same fit as t12_analyse.py), seed sd, wave series, T3/T3b exponents with intervals."""
import numpy as np,json,glob,contextlib,io
src=open('t12_analyse.py').read().split('K=[]')[0]; exec(src)
from predict import root
out={'t12':[],'series':{}}
for (cap,m,u),R in sorted(g.items(),key=lambda q:(q[0][2],q[0][0],-q[0][1])):
    s=root(cap,m if u else .5);k0,w0=1-s.real,s.imag;p,c,r2=fit(R,k0,w0);js=[fit([q],k0,w0)[0][0] for q in R]
    out['t12'].append(dict(cap=cap,m=m if u else .5,urs=bool(u),k=p[0],sd=float(np.std(js)),se=float(np.std(js,ddof=1)/np.sqrt(len(R))),w=p[1],k0=k0,w0=w0,r2=r2))
    if cap in (62,254) and not u:
        # mean over seeds on the common grid; line: k,w fixed to theory, amplitude and phase (and c0,c1, harmonic) free
        Ls=[np.array(d['L'])/ (d['n0']+d['batch']*(np.arange(len(d['L']))+.5))*d['cap'] for d in R];M0=min(map(len,Ls));d=R[0]
        n=d['n0']+d['batch']*(np.arange(M0)+.5);x=n/d['n0'];y=np.mean([l[:M0] for l in Ls],0);q=(x>=2)&(x<=64);x,y=x[q],y[q];lx=np.log(x);wt=1/np.sqrt(x)
        A=np.column_stack([np.ones_like(x),1/x,x**-k0*np.cos(w0*lx),x**-k0*np.sin(w0*lx),x**(-4*k0)*np.cos(2*w0*lx),x**(-4*k0)*np.sin(2*w0*lx)]);cc=np.linalg.lstsq(A*wt[:,None],y*wt,rcond=None)[0]
        ii=np.unique(np.concatenate([np.where(x<8)[0],np.arange(0,len(x),8)]));out['series'][str(cap)]=dict(x=x[ii].tolist(),y=y[ii].tolist(),line=(A@cc)[ii].tolist(),c0=float(cc[0]))
out['t3']=dict(cap=[30,94,190],N_new=[1.01,1.01,None],N_new_lo=[.96,.95,None],N_new_hi=[1.06,1.08,None],D_new=[1.19,1.17,None],D_new_lo=[1.09,1.10,None],D_new_hi=[1.29,1.23,None],
 N60=[1.00,1.02,1.29],N60_lo=[.89,.90,1.20],N60_hi=[1.12,1.15,1.37],D60=[1.18,1.22,1.42],D60_lo=[.99,1.10,1.31],D60_hi=[1.38,1.34,1.53],
 mN=[.98,1.07,1.38],mN_lo=[.91,1.02,1.31],mN_hi=[1.04,1.12,1.45],mD=[.98,1.38,1.59],mD_lo=[.90,1.34,1.52],mD_hi=[1.06,1.43,1.67])
json.dump(out,open('../results/index_runs.json','w'))
for r in out['t12']: print({k:(round(v,3) if isinstance(v,float) else v) for k,v in r.items()})
