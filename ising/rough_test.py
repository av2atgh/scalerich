"""Estimator check: synthetic self-affine fronts of known zeta through the same sq() and fit"""
import sys; sys.argv=['x']
from rough import *
g=np.random.default_rng(0)
for d,L in ((2,2048),(3,256)):
    for z in (.5,.75,1.0,1.25):
        Q=[]
        for _ in range(12):
            if d==2: q=np.arange(L//2+1); a=np.r_[0,q[1:]**-(.5+z)]*(g.normal(size=L//2+1)+1j*g.normal(size=L//2+1)); h=np.fft.irfft(a,L)
            else:
                k=np.fft.fftfreq(L)*L; r=np.hypot(*np.meshgrid(k,k)); r[0,0]=1; a=np.fft.fft2(g.normal(size=(L,L)))*r**-(1+z); a[0,0]=0; h=np.fft.ifft2(a).real.ravel()
            h=np.rint(h/h.std()*30); Q.append(sq(h,d,L))
        S=np.mean(Q,0); q=np.arange(1,len(S)+1); m=(q>=2)&(q<=L//64); print(d,'true',z,'found %.2f'%((-np.polyfit(np.log(q[m]),np.log(S[m]),1)[0]-(d-1))/2))
