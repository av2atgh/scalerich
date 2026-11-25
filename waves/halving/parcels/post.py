import sys,numpy as np; from analyse import *
def diag(D,k0):
    kk=np.log2(640*AC/(D['w']*D['h'])); s=(kk>=k0)&(kk<k0+2); out=[]
    for l in (np.r_[D['w'][s],D['h'][s]],D['w'][s]*D['h'][s]/MI):
        p=(np.log2(l/MI)+.5)%1-.5; z=abs(np.mean(np.exp(2j*np.pi*p))); z2=abs(np.mean(np.exp(4j*np.pi*p))); pk=np.mean(abs(p)<.03)   # +-2% in length
        out.append((z,z2,z**4,pk))
    return out,s.sum()
tot=[]
for n in sys.argv[1:]:
    d,D=load(n); C=curves(D); B=boots(D,300)
    sel=slice(0,6); x=(K+1)[sel]
    sl=lambda c:[-np.polyfit(x,np.log(c[sel,j]),1)[0] for j in (0,1)]
    s=sl(C); r=[(lambda q:q[1]/q[0])(sl(b)) for b in B]; sg=slice(0,5); x5=(K+1)[sg]; s5=[-np.polyfit(x5,np.log(C[sg,j]),1)[0] for j in (0,1)]
    print(n,'without last window: decay side %.3f area %.3f ratio %.2f [%.2f,%.2f];  first five windows ratio %.2f'%(s[0],s[1],s[1]/s[0],*np.percentile(r,[2.5,97.5]),s5[1]/s5[0]))
    for k in (3,4,5):
        o,m=diag(D,k); print('   %5.1f-%5.1f ac n=%d'%(640/2**(k+2),640/2**k,m),'| side: C1 %.2f C2 %.2f (Gaussian C1^4=%.2f) within 2%% of a power of 2: %.2f (uniform .06)'%o[0],'| area: C1 %.2f C2 %.2f (C1^4=%.2f) %.2f'%o[1])
