"""3D: joint fit xi/R (or g) = polynomial((T-Tc) R^(1/nu)), sizes R>=Rmin, against the alternative Tc=0 (free nu). Errors: bootstrap over samples (temperatures of one sample are correlated).
Only temperatures where the last two time bins agree within 2% are used. usage: collapse.py [bootstraps]"""
import sys, numpy as np; from scipy.optimize import minimize
sys.argv=[sys.argv[0],'high']+sys.argv[1:]; import io, contextlib
with contextlib.redirect_stdout(io.StringIO()): import crossings as C
nb=int(sys.argv[2]) if len(sys.argv)>2 else 40; g=np.random.default_rng(1); D={R:C.load(3,R,'af') for R in (4,6,8,10,12)}; D={R:v for R,v in D.items() if v}
def table(q,boot):
    P={}
    for R,(O,T) in D.items():
        o=O[g.integers(0,len(O),len(O))] if boot else O; P[R]=(T,C.obs(o[:,-1],R)[q])
    return P
E=[{R:np.std([C.obs(O[g.integers(0,len(O),len(O)),-1],R)[q] for _ in range(100)],0) for R,(O,T) in D.items()} for q in (0,1)]
ok={R:abs(C.obs(O[:,-1],R)[0]/C.obs(O[:,-2],R)[0]-1)<.02 for R,(O,T) in D.items()}
def fit(P,q,Rmin,win,zero):
    X=[(R,t,y,e) for R,(T,Y) in P.items() if R>=Rmin for t,y,e,k in zip(T,Y,E[q][R],ok[R]) if k and win[0]<=t<=win[1]]; R,t,y,e=np.array(X).T
    def chi(p,ret=False):
        Tc,a=(0.,p[0]) if zero else p
        x=(t-Tc)*R**a; x=x/np.abs(x).max(); z=np.log(y) if q==0 else y; s=e/y if q==0 else e; A=np.vander(x,4)/s[:,None]; c,*_=np.linalg.lstsq(A,z/s,rcond=None); r=((A@c-z/s)**2).sum(); return r
    best=min((minimize(chi,x0,method='Nelder-Mead') for x0 in ([[.3],[.8]] if zero else [[1.6,.5],[1.0,.4],[2.0,.8]])),key=lambda m:m.fun); return best.x,best.fun,len(y)
if __name__=='__main__':
    print({R:len(O) for R,(O,T) in D.items()})
    for q,nm in ((0,'xi/R'),(1,'g')):
        for Rmin in (4,6):
            for win in ((1.2,2.4),(1.2,3.)):
                P=table(q,False); a,c,n=fit(P,q,Rmin,win,False); b,c0,_=fit(P,q,Rmin,win,True); B=np.array([fit(table(q,True),q,Rmin,win,False)[0] for _ in range(nb)])
                print(f'{nm} R>={Rmin} T in {win}: Tc {a[0]:.2f} [{np.percentile(B[:,0],16):.2f},{np.percentile(B[:,0],84):.2f}] 1/nu {a[1]:.2f} [{np.percentile(B[:,1],16):.2f},{np.percentile(B[:,1],84):.2f}] chi2 {c:.1f}/{n-6}  |  Tc=0: 1/nu {b[0]:.2f} chi2 {c0:.1f}/{n-5}',flush=True)
