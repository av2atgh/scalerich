"""Sound of the divisions. Part 1: squares as strings/drums (physical). Part 2: waves in ln x played as tones (sonification)."""
import numpy as np, mpmath as mp, json, math
from scipy.io import wavfile
from beurling_roots import roots
from modes_root import root
SR=44100; F0=110.; NM=int(SR/2/F0)-1   # harmonics below Nyquist
rng=np.random.default_rng(1)
def save(name,y,peak=.5,fade=.02):
    y=np.asarray(y,float); n=int(fade*SR); e=np.ones(len(y)); e[:n]=np.linspace(0,1,n); e[-n:]=np.linspace(1,0,n); y=y*e; y=y/np.abs(y).max()*peak
    wavfile.write('sound/%s.wav'%name,SR,(y*32767).astype(np.int16)); return y
def spec(y,k=8,fmin=40):
    P=np.abs(np.fft.rfft(y*np.hanning(len(y)))); f=np.fft.rfftfreq(len(y),1/SR); pk=[i for i in range(1,len(P)-1) if P[i]>P[i-1] and P[i]>=P[i+1] and f[i]>fmin]
    pk=sorted(pk,key=lambda i:-P[i])[:k]; return [(round(f[i],1),round(20*math.log10(P[i]/P[pk[0]]),1)) for i in sorted(pk)]
# signs and multiplicities by placement
tot=np.zeros(NM+1,dtype=int);sg=np.zeros(NM+1,dtype=int);tot[1]=sg[1]=1
for m in range(1,NM//2+1): tot[2*m::m]+=tot[m]; sg[2*m::m]-=sg[m]
t=np.arange(int(5*SR))/SR
def saw(n,t): # band-limited sawtooth of string n, amplitude prop. to length 1/n, harmonics 1/j
    y=np.zeros_like(t)
    for j in range(1,NM//n+1): y+=np.sin(2*np.pi*F0*n*j*t)/j
    return y/n
S=[None]+[saw(n,t) for n in range(1,NM+1)]
y1=save('1_single_string',S[1]); y2=save('2_squares_in_phase',sum(tot[n]*S[n] for n in range(1,NM+1))); yS=sum(sg[n]*S[n] for n in range(1,NM+1)); y3=save('3_squares_antiphase',yS)
P=np.abs(np.fft.rfft(yS)); P0=P[int(round(F0*5))]; P[int(round(F0*5))-3:int(round(F0*5))+4]=0; print('3 antiphase: strongest residual re 110 Hz: %.0f dB'%(20*math.log10(P.max()/P0)))
print('1 single',spec(y1,5));print('2 in phase',spec(y2,8))
# build-up: one more string every 0.12 s
seq=[];acc=np.zeros(len(t));T=np.arange(int(14*SR))/SR;step=.35
out=np.zeros(len(T));
for n in range(1,NM+1):
    if sg[n]==0: continue
    start=0 if n==1 else 1.5+step*np.log2(n)*4.5; i=int(start*SR)
    if i>=len(T): continue
    out[i:]+=sg[n]*saw(n,T[i:])
save('4_antiphase_buildup',out)
# drums: modes f0/sqrt2*sqrt(p^2+q^2), amplitude 1/f, decay prop to f
def drum(coprime):
    t=np.arange(int(3*SR))/SR;y=np.zeros(len(t))
    for p in range(1,40):
        for q in range(1,40):
            if coprime and math.gcd(p,q)>1: continue
            f=F0*math.hypot(p,q)/math.sqrt(2)
            if f<8000: y+=np.exp(-t*f/60)*np.sin(2*np.pi*f*t)*F0/f
    return y
d1=save('5_drum_single',drum(False));d2=save('6_drum_squares_antiphase',drum(True)); print('modes <8kHz all/coprime',sum(1 for p in range(1,120) for q in range(1,120) if F0*math.hypot(p,q)/2**.5<8000),sum(1 for p in range(1,120) for q in range(1,120) if F0*math.hypot(p,q)/2**.5<8000 and math.gcd(p,q)==1))
# Part 2: waves. 14.1347 -> 110 Hz
K=300; z=[mp.zetazero(k) for k in range(1,K+1)]; c=np.array([complex(1/(r*mp.zeta(r,derivative=1))) for r in z]); g=np.array([float(r.imag) for r in z]); sc=F0/g[0]
t=np.arange(int(8*SR))/SR
chord=lambda gg,cc: sum(np.real(c_*np.exp(2j*np.pi*sc*g_*t)) for g_,c_ in zip(gg,cc))
y7=save('7_riemann_zeros_balance',chord(g,c)); print('7 zeros',spec(y7,8),' zeros*scale',np.round(g[:8]*sc,1))
# control: Poisson levels with same smooth density and same amplitude envelope
Nsm=lambda T:T/2/np.pi*np.log(T/2/np.pi/np.e)+7/8
tt=np.linspace(10,600,200000);lv=np.sort(rng.uniform(Nsm(g[0])-.5,K,K));gp=np.interp(lv,Nsm(tt),tt); save('8_control_random_levels',chord(gp,c))
un=np.diff(Nsm(g));up=np.diff(Nsm(gp)); print('unfolded gaps <0.2: zeros %.3f, random %.3f'%((un<.2).mean(),(up<.2).mean()), ' smallest beat Hz: zeros %.2f random %.3f'%((np.diff(g)*sc).min(),(np.diff(gp)*sc).min()))
# golden and 1/3: N(x)/x, waves decay as x^(beta-1), ln x = 2 pi sc t
def div(zr,h,dur=8):
    t=np.arange(int(dur*SR))/SR; y=np.zeros(len(t))
    for r,hh in zip(zr,h):
        if r.imag*sc<SR/2-500: y+=np.real(np.exp((r.real-1)*2*np.pi*sc*t+2j*np.pi*r.imag*sc*t)/(r*hh))
    return y
gr=(5**.5-1)/2
for nm,r in (('9_golden_division',gr),('10_division_one_third',1/3)):
    zr=roots(r,1500);h=-(zr**0)*(r**zr*math.log(r)+(1-r)**zr*math.log(1-r)); y=save(nm,div(zr,h)); n=len(y); rms=lambda a,b:np.sqrt(np.mean(y[int(a*SR):int(b*SR)]**2))
    print(nm,spec(y,6),'rms 0.02-.1 s %.4f, .5-1 s %.4f, 3-4 s %.4f'%(rms(.02,.1),rms(.5,1),rms(3,4)))
zr=np.array([root(45,1)]); y=np.zeros(1); print('random a=45: decay time %.4f s (normalised by x)'%(1/((1-zr[0].real)*2*np.pi*sc)),' uniform split: no root, silent')
import os; print(sorted(os.listdir('sound')))
