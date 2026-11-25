"""Largest-first rectangles cut across the long side, Beta(a,a) fractions, window w/h = sqrt2, area 1.
One tree grown to xmax gives N(x) (cuts), D(x) (vertical - horizontal), L(x) (wall length) for all x."""
import numpy as np, sys, json, time
from scipy.optimize import least_squares
from theory import area_root
def tree(rng,a,xmax,edges,ratio):
    nb=len(edges); N=np.zeros(nb);D=np.zeros(nb);L=np.zeros(nb)
    w=np.array([ratio**.5]);h=1/w
    while len(w):
        A=w*h; v=w>=h; i=np.searchsorted(edges,-np.log(A)-1e-12)   # counted for ln x >= -ln A
        N+=np.bincount(i,minlength=nb+1)[:nb]; D+=np.bincount(i,weights=np.where(v,1.,-1.),minlength=nb+1)[:nb]
        L+=np.bincount(i,weights=np.minimum(w,h),minlength=nb+1)[:nb]
        u=rng.beta(a,a,len(w)); u1=1-u
        w=np.concatenate([np.where(v,w*u,w),np.where(v,w*u1,w)]); h=np.concatenate([np.where(v,h,h*u),np.where(v,h,h*u1)])
        k=w*h*xmax>=1; w=w[k];h=h[k]
    return np.cumsum(N),np.cumsum(D),np.cumsum(L)
def fitwave(lx,y,se,re0,im0,smooth):
    """y = smooth basis + Re(C x^rho); free Re, Im; fit in y/se"""
    def cols(p): 
        e=np.exp(p[0]*lx); return np.column_stack(smooth(lx)+[e*np.cos(p[1]*lx),e*np.sin(p[1]*lx)])
    def r(p):
        M=cols(p)/se[:,None]; c=np.linalg.lstsq(M,y/se,rcond=None)[0]; return M@c-y/se
    s=least_squares(r,[re0,im0]); return s.x
if __name__=='__main__':
    res={}; per=2*np.log(2); K=8  # 8 bins.. per factor 4
    for a,kmax,n in ((10,8,1500),(20,8,1500),(45,8,1500),(59.55,8,1500),(120,8,1500),(200,8,1500)):
        t=time.time(); rng=np.random.default_rng(int(a*10)); edges=np.arange(0,kmax*16+1)*per/16; xmax=np.exp(edges[-1])
        R=np.array([tree(rng,a,xmax*1.0000001,edges,2**.5) for _ in range(n)])  # n x 3 x nb
        x=np.exp(edges); m=R.mean(0); v=R.var(0,ddof=1); v[2]/=1
        ar=area_root(a,None if a>=30 else 1j*9.06); sd=(1+ar)/2
        # variance exponents over period-averaged windows (factor 4 in x), windows 4..8
        vn=[np.array([np.mean((v[q]/x)[k*16:(k+1)*16]) for k in range(3,kmax)]) for q in (0,1)]
        ex=[1+np.polyfit(np.arange(len(u)),np.log(u),1)[0]/per for u in vn]
        o=dict(a=a,area=ar.real,side=sd.real,expN=ex[0],predN=max(1,2*ar.real),expD=ex[1],predD=max(1,2*sd.real),vN=vn[0].tolist(),vD=vn[1].tolist())
        sel=(edges>2.5)
        se=np.sqrt(v[:,sel]/n); lx=edges[sel]
        o['D_wave_fit']=fitwave(lx,m[1][sel],se[1],sd.real,sd.imag,lambda l:[np.exp(0*l)]).tolist(); o['D_pred']=[sd.real,sd.imag]
        z=(R[:,:,-1]-m[:,-1])/R[:,:,-1].std(0); o['kurtN']=float((z[:,0]**4).mean()-3); o['kurtD']=float((z[:,1]**4).mean()-3)
        o['ampD_over_sd']=float(np.abs(m[1][-17:]).max()/np.sqrt(v[1][-1])); o['ampN']=float(np.ptp((m[0]+1)[-17:]/x[-17:])/np.mean((m[0]+1)[-17:]/x[-17:]))
        res[a]=o
        print(a,'area %.3f side %.3f | var exp N %.3f (pred %.3f)  D %.3f (pred %.3f)'%(ar.real,sd.real,ex[0],o['predN'],ex[1],o['predD']),'| D wave',np.round(o['D_wave_fit'],3),'pred',np.round(o['D_pred'],3),'| max|ED|/sd %.2f'%o['ampD_over_sd'],'kurt %.2f %.2f'%(o['kurtN'],o['kurtD']),'%.0fs'%(time.time()-t))
        print('   var/x windows N',np.round(vn[0],3),'D',np.round(vn[1],3),flush=True)
        np.savez('results/sim_a%g.npz'%a,x=x,mean=m,var=v)
    json.dump(res,open('results/sim.json','w'),indent=1)
