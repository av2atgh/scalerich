"""Largest-first division of the unit square into polygons: centroid cuts (non-GIA).
rule 0 centroid, random angle; 1 balanced = centroid, perpendicular to the major axis; 2 SR-type uniform point, random angle."""
import numpy as np, numba as nb, sys, time, json
from scipy.optimize import least_squares
@nb.njit
def grow(rule,xmax,dl,nbin,seed,fr):
    np.random.seed(seed); MV=24
    cap=4096; st=np.zeros((cap,MV,2)); nv=np.zeros(cap,nb.int64); top=1
    st[0,0]=(0.,0.);st[0,1]=(1.,0.);st[0,2]=(1.,1.);st[0,3]=(0.,1.);nv[0]=4
    N=np.zeros(nbin+1); nf=0; P=np.zeros((MV,2)); Q=np.zeros((MV,2)); Rr=np.zeros((MV,2)); ds=np.zeros(MV)
    while top>0:
        top-=1; n=nv[top]
        for i in range(n): P[i,0]=st[top,i,0];P[i,1]=st[top,i,1]
        ox=P[0,0];oy=P[0,1];A=0.;cx=0.;cy=0.;xx=0.;yy=0.;xy=0.
        for i in range(n):
            j=(i+1)%n; x0=P[i,0]-ox;y0=P[i,1]-oy;x1=P[j,0]-ox;y1=P[j,1]-oy; c=x0*y1-x1*y0
            A+=c/2;cx+=(x0+x1)*c/6;cy+=(y0+y1)*c/6
            xx+=(x0*x0+x0*x1+x1*x1)*c/12;yy+=(y0*y0+y0*y1+y1*y1)*c/12;xy+=(x0*y1+2*x0*y0+2*x1*y1+x1*y0)*c/24
        if A*xmax<1: continue
        b=int(np.ceil(-np.log(A)/dl-1e-9)); 
        if b<0:b=0
        if b<=nbin:N[b]+=1
        cx/=A;cy/=A; xx=xx/A-cx*cx;yy=yy/A-cy*cy;xy=xy/A-cx*cy
        if rule==1: th=0.5*np.arctan2(2*xy,xx-yy)           # normal along the major axis
        else: th=np.random.random()*np.pi
        nx=np.cos(th);ny=np.sin(th)
        if rule==2:
            # uniform point in polygon by fan triangulation
            t=np.random.random()*A;k=1
            while k<n-2:
                x0=P[k,0]-ox;y0=P[k,1]-oy;x1=P[k+1,0]-ox;y1=P[k+1,1]-oy;c=(x0*y1-x1*y0)/2
                if t<c: break
                t-=c;k+=1
            r1=np.sqrt(np.random.random());r2=np.random.random()
            cx=r1*((1-r2)*(P[k,0]-ox)+r2*(P[k+1,0]-ox));cy=r1*((1-r2)*(P[k,1]-oy)+r2*(P[k+1,1]-oy))
        px=cx+ox;py=cy+oy
        for i in range(n): ds[i]=(P[i,0]-px)*nx+(P[i,1]-py)*ny
        nq=0;nr=0
        for i in range(n):
            j=(i+1)%n
            if ds[i]>=0: Q[nq]=P[i];nq+=1
            else: Rr[nr]=P[i];nr+=1
            if (ds[i]>=0)!=(ds[j]>=0):
                t=ds[i]/(ds[i]-ds[j]);zx=P[i,0]+t*(P[j,0]-P[i,0]);zy=P[i,1]+t*(P[j,1]-P[i,1])
                Q[nq,0]=zx;Q[nq,1]=zy;nq+=1;Rr[nr,0]=zx;Rr[nr,1]=zy;nr+=1
        if nf<len(fr):
            a2=0.
            for i in range(nq):
                j=(i+1)%nq;a2+=((Q[i,0]-ox)*(Q[j,1]-oy)-(Q[j,0]-ox)*(Q[i,1]-oy))/2
            fr[nf]=a2/A;nf+=1
        if nq>MV-2 or nr>MV-2: return N,-1
        for (n2,w) in ((nq,0),(nr,1)):
            nv[top]=n2
            for i in range(n2):
                st[top,i]=Q[i] if w==0 else Rr[i]
            top+=1
    return N,nf
if __name__=='__main__':
    per=np.log(2); m=16; kk=15; nbin=m*kk; dl=per/m; lx=np.arange(nbin+1)*dl; x=np.exp(lx); out={}
    for rule,name,n in ((2,'uniform',600),(0,'centroid',1200),(1,'balanced',1200)):
        t=time.time(); fr=np.zeros(200000); Rs=[];F=[]
        for s in range(n):
            N,nf=grow(rule,x[-1]*(1+1e-9),dl,nbin,s+1,fr); assert nf>=0
            Rs.append(np.cumsum(N)); 
            if s<20:F.append(fr[200:nf].copy())
        R=np.array(Rs); F=np.concatenate(F); mean=R.mean(0);v=R.var(0,ddof=1); fm=np.minimum(F,1-F)
        # iid prediction: E[f^s+(1-f)^s]=1
        g=lambda s:np.mean(np.exp(s*np.log(fm))+np.exp(s*np.log1p(-fm)))-1
        s=(0.8+9.06j) if rule!=2 else None
        if s is not None:
            for _ in range(60):
                d=(g(s+1e-5)-g(s))/1e-5; s-=g(s)/d
        vw=np.array([np.mean((v/x)[k*m:(k+1)*m]) for k in range(5,kk)]); ex=1+np.polyfit(np.arange(len(vw)),np.log(vw),1)[0]/per
        o=dict(meanf=float(fm.mean()),minf=float(fm.min()),varexp=float(ex),rho_iid=None if s is None else [s.real,s.imag],vw=vw.tolist())
        sel=lx>4; l=lx[sel]
        se=np.sqrt(v[sel]/n)
        def cols(p):
            e=np.exp(p[0]*l);return np.column_stack([np.exp(l),1+0*l,e*np.cos(p[1]*l),e*np.sin(p[1]*l)])
        def r(p):
            M=cols(p)/se[:,None];c=np.linalg.lstsq(M,mean[sel]/se,rcond=None)[0];return M@c-mean[sel]/se
        fit=least_squares(r,[0.75,9.06]); o['fit']=fit.x.tolist(); o['chi2']=float((fit.fun**2).mean())
        o['ptp_last_octave']=float(np.ptp(mean[-m-1:]/x[-m-1:])/np.mean(mean[-m-1:]/x[-m-1:]))
        out[name]=o; print(name,'mean f %.4f min %.4f'%(o['meanf'],o['minf']),'rho iid',s,'| mean-wave fit',np.round(fit.x,3),'chi2/pt %.2f'%o['chi2'],'| var exp %.3f'%ex,'ptp %.4f'%o['ptp_last_octave'],'%.0fs'%(time.time()-t)); print('  var/x',np.round(vw,4),flush=True)
        np.savez('results/poly_%s.npz'%name,x=x,mean=mean,var=v)
    json.dump(out,open('results/poly.json','w'),indent=1)
