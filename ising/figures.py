import numpy as np, json, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from scipy.optimize import brentq
from model import *
plt.rcParams.update({'font.size':9,'legend.frameon':False,'legend.fontsize':8})
col={8:'#9ecae1',16:'#4292c6',32:'#08306b'}
fig,ax=plt.subplots(2,2,figsize=(7,6.4)); a,b,c,d=ax.ravel()
L=256; lab=partition(L,64,'sr',4); I,J,W=bonds(lab); s=np.ones(L*L,np.int8)
sw(L*L,I,J,np.where(W,.5/32,1.),1/1.95,lab.ravel(),64,s,300,1,5)
a.imshow(s.reshape(L,L),cmap='gray_r',vmin=-1.6,vmax=2.4,interpolation='nearest')
for ax_,f in ((0,a.hlines),(1,a.vlines)):
    w=np.argwhere(np.diff(lab,axis=ax_)!=0)
    f(w[:,ax_]+.5,w[:,1-ax_]-.5,w[:,1-ax_]+.5,color='#d6604d',lw=.8)
a.set_xticks([]); a.set_yticks([]); a.set_title('random partition, $T=1.95$',fontsize=9)
for l in (8,16,32):
    for N,m in ((64,'o'),(256,'s')):
        z=np.load(f'results/scan_grid_c1.0_l{l}_N{N}.npz'); T,A=z['T'],z['A']; n=l*l*N
        C=((A[:,:,1]-A[:,:,0]**2)*n/T**2).mean(0); U=1-A[:,:,3].mean(0)/3/A[:,:,2].mean(0)**2
        ls='--' if N==64 else '-'
        if l<32: b.plot(T,C,ls,marker=m,ms=3,color=col[l],label=f'$\\ell={l}$, {N}')
        c.plot(T,U,ls,marker=m,ms=3,color=col[l],label=f'$\\ell={l}$, {N}')
T2=brentq(lambda T:float(m1sq(T))/T-np.log(1+2**.5)/2,1,2.26)
for x in (b,c): x.axvline(TC0,color='k',lw=.7,ls=':'); x.axvline(T2,color='#d6604d',lw=.9); x.set_xlabel('$T/J$')
b.set_ylabel('specific heat per spin'); b.legend(loc='upper left',bbox_to_anchor=(0,.98)); b.set_ylim(0,1.25); b.set_title('periodic squares, $p\\ell=1$',fontsize=9)
c.set_ylabel('Binder cumulant'); c.set_xlim(1.4,2.3); c.legend(loc='upper right',bbox_to_anchor=(.98,1)); c.set_title('periodic squares, $p\\ell=1$',fontsize=9)
f=lambda g:(lambda A:1-A[:,:,3]/3/A[:,:,2]**2)(np.load(f'results/magnify_g{g}.npz')['A'])
r=f(0); Ts=np.load('results/magnify_g0.npz')['T']
for k,(T,q) in enumerate(zip(Ts,('#fdae6b','#f16913','#a63603','#525252'))):
    D=[r[:,k]-f(g)[:,k] for g in (1,2,4,8)]
    d.errorbar([8,16,32,64],[x.mean() for x in D],[x.std()/12**.5 for x in D],marker='o',ms=3,color=q,label=f'$T={T}$')
d.axhline(0,color='k',lw=.7,ls=':'); d.set_xscale('log',base=2); d.set_xticks([8,16,32,64],['8','16','32','64']); d.set_xlabel('domain size $\\ell$')
d.set_ylabel('superspin $-$ full Binder cumulant'); d.legend(); d.set_title('random partitions, $p\\ell=0.5$',fontsize=9)
fig.tight_layout()
for x,t in zip((a,b,c,d),'abcd'): x.text(-.02,1.03,f'({t})',transform=x.transAxes,ha='right',va='bottom')
fig.savefig('fig_two_transitions.pdf'); fig.savefig('/private/tmp/claude-501/s/564898408929/scratchpad/fig.png',dpi=130)
print('T2 grid c=1',T2); 
for k in (.21,.24): print('T2 sr c=.5 kc',k,brentq(lambda T:.5*float(m1sq(T))/T-k,.5,2.26))
