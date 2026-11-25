"""Diagnostic (after seeing the data): does the +13% at cap 510 come from harmonics missing in the registered fit or from the window?"""
import numpy as np,json,glob
from scipy.optimize import least_squares
from predict import root
for cap in (254,510):
    R=[json.load(open(f)) for f in glob.glob('out/t1_*.json')];R=[d for d in R if d['cap']==cap];s=root(cap);k0,w0=1-s.real,s.imag
    for lo in (2,4,8):
        for H in (2,3,4,6):
            X=[];Y=[]
            for d in R:
                L=np.array(d['L']);n=d['n0']+d['batch']*(np.arange(len(L))+.5);q=(n>=lo*d['n0'])&(n<=64*d['n0']);X.append(n[q]/d['n0']);Y.append(L[q]/n[q]*cap)
            x=np.concatenate(X);y=np.concatenate(Y);lx=np.log(x);wt=1/np.sqrt(x)
            def M(p):
                k,w=p;c=[np.ones_like(x),1/x]
                for h in range(1,H+1): c+=[x**(-h*h*k)*np.cos(h*w*lx),x**(-h*h*k)*np.sin(h*w*lx)]
                return np.column_stack(c)*wt[:,None]
            def r(p): m=M(p);c=np.linalg.lstsq(m,y*wt,rcond=None)[0];return m@c-y*wt
            b=min((least_squares(r,[k0*f,w0]) for f in (.7,1,1.4)),key=lambda q:q.cost)
            print(cap,'window from %dx'%lo,'harmonics',H,'k %.4f (theory %.4f, ratio %.2f) w %.3f (%.3f)'%(b.x[0],k0,b.x[0]/k0,b.x[1],w0))
