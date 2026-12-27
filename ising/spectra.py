"""Signal dm/dH against the applied field (slow linear drive: H = time) in two cycles on the same weak bonds. A share c2 of the random-field variance is frozen, the rest is new.
r: correlation of the detrended signals of cycles 1 and 2; r0: same with another sample (control); coh: by frequency band; slope of the spectrum inside one cycle."""
import sys,json
from discriminate import *
from scipy.ndimage import gaussian_filter1d as gf
def signal(L,d,W,p,h,k,nb=2048):
    r,q=order(L,d,W,p,h); n=L**d; M=np.maximum.accumulate(r.astype(float)+k*np.arange(n)); a,b=M[n//4],M[3*n//4]; return M,a,b
def sig(M,a,b,nb): x=np.histogram(M,np.linspace(a,b,nb+1))[0].astype(float); return x-gf(x,nb/16)
if __name__=='__main__':
    d,L,ns=map(int,sys.argv[1:4]); kind=sys.argv[4]; k=1e-4 if d==2 else 3e-4; nb=1024; out={}
    for p,sg in ((.09,.3),(.3,.3),(.6,.3)):
        for fr in (0.,.9):
            X=[];Y=[]
            for sd in range(ns):
                W=walls(lab_(d,L,'side',sd)); V=W if kind=='side' else scatter(W,np.random.default_rng(sd+5000)); g=np.random.default_rng(sd+99); f0=g.normal(0,1,L**d); Ms=[]
                for c_ in (0,1): Ms.append(signal(L,d,V,p,(sg*(fr**.5*f0+(1-fr)**.5*g.normal(0,1,L**d))).astype(np.float32),k))
                a,b=Ms[0][1:]; X.append(sig(Ms[0][0],a,b,nb)); Y.append(sig(Ms[1][0],a,b,nb))
            X=np.array(X);Y=np.array(Y); cc=lambda u,v:np.corrcoef(u,v)[0,1]; r=[cc(x,y) for x,y in zip(X,Y)]; r0=[cc(X[i],Y[(i+1)%ns]) for i in range(ns)]
            fx=np.fft.rfft(X*np.hanning(nb));fy=np.fft.rfft(Y*np.hanning(nb)); bd=[(8,24),(24,72),(72,216),(216,512)]
            coh=[round(float((fx*fy.conj()).real[:,u:v].sum()/np.sqrt((abs(fx)**2)[:,u:v].sum()*(abs(fy)**2)[:,u:v].sum())),2) for u,v in bd]; P=(abs(fx)**2).mean(0); pb=[P[u:v].mean() for u,v in bd]; sl=np.polyfit(np.log([u*v for u,v in bd]),np.log(pb),1)[0]*2
            out[f'{p}:{sg}:{fr}']=[np.mean(r),np.std(r)/ns**.5,np.mean(r0),np.std(r0)/ns**.5,coh,sl]
            print(f'{kind:7s} d={d} p/s={p/sg:.1f} frozen {fr}: r {np.mean(r):.3f}({np.std(r)/ns**.5:.3f}) control {np.mean(r0):.3f}({np.std(r0)/ns**.5:.3f}) coherence low->high f {coh} spectrum slope {sl:.2f}',flush=True)
    json.dump(out,open(f'results/spectra_{kind}_d{d}_L{L}.json','w'))
