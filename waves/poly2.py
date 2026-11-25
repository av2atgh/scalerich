"""Centroid and balanced rules, late-window analysis. Balanced: first cut at a random angle, so the cells are not exact rectangles
(a square has no major axis; from an exact axis-aligned square the rule is plain halving)."""
import numpy as np, json, time
import poly, numba as nb, inspect
from scipy.optimize import least_squares, curve_fit
src=inspect.getsource(poly.grow)
src=src.replace("if rule==1: th=","if rule==1 and A<0.9: th=")
ns={'np':np,'nb':nb}; exec(src,ns); grow=ns['grow']
per=np.log(2);m=16;kk=18;nbin=m*kk;dl=per/m;lx=np.arange(nbin+1)*dl;x=np.exp(lx);out={}
for rule,name,n in ((0,'centroid',800),(1,'balanced',800)):
    t=time.time();fr=np.zeros(200000);Rs=[];F=[]
    for s in range(n):
        N,nf=grow(rule,x[-1]*(1+1e-9),dl,nbin,s+1,fr);assert nf>=0
        Rs.append(np.cumsum(N)); 
        if s<20:F.append(fr[500:nf].copy())
    R=np.array(Rs);F=np.concatenate(F);fm=np.minimum(F,1-F);mean=R.mean(0);v=R.var(0,ddof=1)
    g=lambda s:np.mean(np.exp(s*np.log(fm))+np.exp(s*np.log1p(-fm)))-1
    s=.8+9.06j
    for _ in range(60):
        d=(g(s+1e-5)-g(s))/1e-5;s-=g(s)/d
    # projection: complex amplitude of N/x at the wave frequency, per octave and per tree
    def proj(om,y): # remove octave mean, project on exp(-i om lx) over octave windows
        return np.array([[0]])
    H=np.array([[np.mean((R[:,k*m:(k+1)*m]/x[k*m:(k+1)*m])*np.exp(-1j*2*np.pi/per*lx[k*m:(k+1)*m]),axis=1)] for k in range(6,kk)])[:,0,:]  # windows x trees
    amp2=np.mean(abs(H)**2,axis=1); k=np.arange(6,kk); half=k>=kk-6
    sl=np.polyfit(k[half]*per,np.log(amp2[half]),1)[0]/2+1; sl_all=np.polyfit(k*per,np.log(amp2),1)[0]/2+1
    mamp=abs(H.mean(1)); slm=np.polyfit(k[half]*per,np.log(mamp[half]),1)[0]+1
    rat=H[-1]/H[-7] ; corr=abs(np.vdot(H[-7],H[-1]))/np.sqrt((abs(H[-7])**2).sum()*(abs(H[-1])**2).sum())
    # bootstrap se
    rng=np.random.default_rng(0);bs=[]
    for _ in range(200):
        i=rng.integers(0,n,n);bs.append(np.polyfit(k[half]*per,np.log(np.mean(abs(H[:,i])**2,axis=1))[half],1)[0]/2+1)
    vw=np.array([np.mean((v/x)[q*m:(q+1)*m]) for q in range(6,kk)])
    # frequency shift: phase drift of H relative to 2pi/ln2
    z=np.array([np.vdot(H[q],H[q+1]) for q in range(len(H)-6,len(H)-1)]); dw=np.angle(z.sum())/per
    var2=1+np.polyfit(k[half]*per,np.log(vw[half]),1)[0]
    o=dict(meanf=fm.mean(),minf=fm.min(),rho_iid=[s.real,s.imag],Re_from_amp=sl,se=float(np.std(bs)),Im=2*np.pi/per+dw,Re_from_mean=slm,half_var_exp=var2/2,coherence=corr,varexp=var2,rms_rel=np.sqrt(v[-1])/mean[-1],vw=vw.tolist())
    out[name]=o;print(name,{a:(np.round(b,4) if not isinstance(b,list) else np.round(b,4)) for a,b in o.items()},'%.0fs'%(time.time()-t),flush=True)
json.dump(out,open('results/poly2.json','w'),indent=1,default=float)
