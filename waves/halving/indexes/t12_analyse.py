import numpy as np,json,glob,re
from scipy.optimize import least_squares
from predict import root
def fit(runs,k0,w0):
    X=[];Y=[]
    for d in runs:
        L=np.array(d['L']);n=d['n0']+d['batch']*(np.arange(len(L))+.5);s=(n>=2*d['n0'])&(n<=64*d['n0']); X.append(n[s]/d['n0']);Y.append(L[s]/n[s]*d['cap'])
    x=np.concatenate(X);y=np.concatenate(Y);lx=np.log(x)
    # equal weight per ln n
    wt=1/np.sqrt(x)
    def M(p):
        k,w=p;a=x**-k;b=x**(-4*k);return np.column_stack([np.ones_like(x),1/x,a*np.cos(w*lx),a*np.sin(w*lx),b*np.cos(2*w*lx),b*np.sin(2*w*lx)])
    def r(p):
        m=M(p)*wt[:,None];c=np.linalg.lstsq(m,y*wt,rcond=None)[0];return m@c-y*wt
    best=min((least_squares(r,[k,w0*f]) for k in (k0*.6,k0,k0*1.5) for f in (.97,1,1.03)),key=lambda q:q.cost)
    m=M(best.x)*wt[:,None];c=np.linalg.lstsq(m,y*wt,rcond=None)[0]; m0=np.column_stack([np.ones_like(x),1/x])*wt[:,None];c0=np.linalg.lstsq(m0,y*wt,rcond=None)[0]
    return best.x,c,1-np.sum((m@c-y*wt)**2)/np.sum((m0@c0-y*wt)**2)
g={}
for f in sorted(glob.glob('out/t[12]_*.json')):
    d=json.load(open(f));g.setdefault((d['cap'],d['m'],d['urs']),[]).append(d)
K=[]
for (cap,m,u),R in sorted(g.items(),key=lambda q:(q[0][2],q[0][0],-q[0][1])):
    s=root(cap,m if u else .5); p,c,r2=fit(R,1-s.real,s.imag)
    js=[fit([q],1-s.real,s.imag)[0][0] for q in R] if len(R)>1 else [np.nan]
    print('cap %d %s seeds %d pages0 %d | decay k fit %.3f (seed sd %.3f) theory %.3f ratio %.2f | freq fit %.3f theory %.3f | mean pages*cap/n %.3f theory 1/ln2=1.443 | wave part explains %.1f%% of the variation; amplitude at 2N0 %.3f'%(cap,'even' if not u else 'URS m=%g'%m,len(R),R[0]['pages0'],p[0],np.std(js),1-s.real,p[0]/(1-s.real),p[1],s.imag,c[0],100*r2,np.hypot(c[2],c[3])*2**-p[0]/c[0]))
    if not u: K.append((cap,p[0]))
K=np.array(K)
if len(K)>1:
    sel=np.array([1-root(int(c)).real<1 for c in K[:,0]]); print('slope ln k vs ln b (kappa<1):',np.polyfit(np.log(K[sel,0]),np.log(K[sel,1]),1)[0] if sel.sum()>1 else None)
