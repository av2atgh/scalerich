import numpy as np, json, math
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from math import comb, log, pi, sqrt
from modes_root import root
from beurling_roots import roots
C1,C2,C3,INK,MUTED='#2a78d6','#eb6834','#1baf7a','#262625','#8a8980'
plt.rcParams.update({'font.size':8.5,'axes.linewidth':.6,'axes.spines.top':False,'axes.spines.right':False,'legend.frameon':False,'legend.fontsize':7.5,
 'lines.linewidth':1.3,'font.family':'serif','mathtext.fontset':'cm','savefig.dpi':300,'text.color':INK,'axes.labelcolor':INK})
def lab(ax,s): ax.text(-.16,1.04,s,transform=ax.transAxes,fontweight='bold',va='bottom')
def M(x,r):
    t=0;a=0
    while r**a*x>=1-1e-12:
        b=0
        while r**a*(1-r)**b*x>=1-1e-12: t+=comb(a+b,a);b+=1
        a+=1
    return t
# Fig 1
f,ax=plt.subplots(1,2,figsize=(7,2.7)); r=1/3; z=roots(r,1500); d=-(r**z*log(r)+(1-r)**z*log(1-r)); H=-r*log(r)-(1-r)*log(1-r)
lx=np.linspace(2.3,5.8,1400); x=np.exp(lx); n=np.array([M(v,r) for v in x])
wv=lambda Z,D:np.array([(2*(v**Z/(Z*D)).real).sum() for v in x])
k=z.imag<40
ax[0].plot(x,n/x,color=MUTED,lw=2.2,label='$N(x)$, exact'); ax[0].plot(x,(x/H-1+wv(z[k],d[k]))/x,color=C2,lw=1,label=r'roots with Im$\,\rho<40$')
ax[0].plot(x,(x/H-1+wv(z,d))/x,color=C1,lw=.8,label=r'roots with Im$\,\rho<1500$'); ax[0].plot(x,(x/H-1)/x,color=INK,ls='--',lw=.9,label='smooth part')
ax[0].set_xscale('log');ax[0].set_xlabel('$x$');ax[0].set_ylabel('$N(x)/x$');ax[0].set_ylim(1.0,1.8);ax[0].legend(loc='lower right',ncol=1);lab(ax[0],'(a)')
zz=z[z.imag<60]; ax[1].plot(zz.real,zz.imag,'o',ms=4.5,color=C1,label='$r=1/3$ (non-lattice)')
g=(sqrt(5)-1)/2; T=log((1+sqrt(5))/2); kk=np.arange(0,5); ax[1].plot(1+0*kk[1:],2*pi*kk[1:]/T,'s',ms=4.5,color=C2,label='golden (lattice)'); ax[1].plot(-1+0*kk,pi*(2*kk+1)/T,'s',ms=4.5,color=C2)
b=[root(45,1),root(45,2)]; ax[1].plot([v.real for v in b],[v.imag for v in b],'^',ms=5,color=C3,label='random, $a=45$')
ax[1].axvline(.5,color=MUTED,lw=.8,ls=':');ax[1].axvline(1,color=MUTED,lw=.8);ax[1].set_xlim(-2.6,1.2);ax[1].set_ylim(0,84);ax[1].set_yticks([0,20,40,60]);ax[1].set_xlabel(r'Re$\,\rho$');ax[1].set_ylabel(r'Im$\,\rho$')
ax[1].legend(loc='upper left',bbox_to_anchor=(-.02,1.0),handletextpad=.3);lab(ax[1],'(b)');f.tight_layout(w_pad=2);f.savefig('fig/fig1.pdf');f.savefig('fig/fig1.png',dpi=130)
# Fig 2
f,ax=plt.subplots(1,2,figsize=(7,2.8)); A=np.geomspace(8,220,80); R=np.array([root(a,1).real for a in A])
for dd,c,t in ((1,C1,'area'),(2,C2,'side, $d=2$'),(3,C3,'side, $d=3$')): ax[0].plot(A,(R+dd-1)/dd,color=c,label=t)
for dd,c,y in ((1,C1,59.55),(2,C2,29.85),(3,C3,19.92)): ax[0].plot([y],[.5],'o',ms=5,color=c,mec='w',mew=.8)
ax[0].legend(loc='lower right')
ax[0].axhline(.5,color=MUTED,lw=.8,ls=':');ax[0].axhline(1,color=MUTED,lw=.6);ax[0].set_xscale('log');ax[0].set_xticks([10,20,30,60,100,200],['10','20','30','60','100','200']);ax[0].minorticks_off()
ax[0].set_ylim(-1.2,1.05);ax[0].set_xlabel('$a$');ax[0].set_ylabel(r'Re$\,$of leading wave root');lab(ax[0],'(a)')
S=json.load(open('results/sim_d.json'))
for key,dd,nm,c,mk,tx in (('expN',2,'area',C1,'o','$N$, $d=2$'),('expD',2,'side',C2,'s','$D$, $d=2$'),('expD',3,'side',C3,'^','$D$, $d=3$')):
    o=[v for v in S.values() if v['d']==dd]; ax[1].errorbar([v['a'] for v in o],[v[key] for v in o],[v['se'+key[-1]] for v in o],fmt=mk,ms=4.5,color=c,lw=.8,label=tx)
    q=1 if nm=='area' else dd; ax[1].plot(A,np.maximum(1,2*(R+q-1)/q),color=c,lw=1)
ax[1].set_xscale('log');ax[1].set_xticks([10,20,30,60,100,200],['10','20','30','60','100','200']);ax[1].minorticks_off();ax[1].set_xlabel('$a$');ax[1].set_ylabel('variance exponent');ax[1].legend(loc='upper left');lab(ax[1],'(b)')
f.tight_layout(w_pad=2);f.savefig('fig/fig2.pdf');f.savefig('fig/fig2.png',dpi=130)
# Fig 3
f,ax=plt.subplots(1,2,figsize=(7,2.7)); v=S['2_200']; 
for k,c,mk,p,t in (('vN',C1,'o',v['predN'],'$N$'),('vD',C2,'s',v['predD'],'$D$')):
    u=np.array(v[k]); e=1+np.diff(np.log(u))/v['per']; xx=4.**(np.arange(len(e))+1); ok=xx>=16
    ax[0].plot(xx[ok],e[ok],mk+'-',ms=4.5,color=c,lw=1,label=t); ax[0].axhline(p,color=c,lw=.9,ls='--')
ax[0].set_xscale('log');ax[0].set_ylim(1.35,2);ax[0].set_xlabel('$x$');ax[0].set_ylabel('local variance exponent');ax[0].legend(loc='lower right');lab(ax[0],'(a)')
P=json.load(open('results/poly2.json')); un=np.load('results/poly_uniform.npz'); m=16
for nm,c,mk,t in (('balanced',C2,'s','centroid, long axis'),('centroid',C3,'^','centroid, random angle')):
    vw=np.array(P[nm]['vw']); ax[1].plot(2.**(np.arange(6,6+len(vw))+.5),vw,mk+'-',ms=4.5,lw=1,color=c,label=t)
q=un['var']/un['x']; w=[np.nanmean(q[k*m:(k+1)*m]) for k in range(5,15)]; ax[1].plot(2.**(np.arange(5,15)+.5),w,'o-',ms=4.5,lw=1,color=C1,label='uniform point, random angle')
ax[1].set_xscale('log');ax[1].set_yscale('log');ax[1].set_xlabel('$x$');ax[1].set_ylabel('Var$\\,N(x)/x$');ax[1].legend(loc='upper left');ax[1].set_ylim(.03,3e4);lab(ax[1],'(b)')
f.tight_layout(w_pad=2);f.savefig('fig/fig3.pdf');f.savefig('fig/fig3.png',dpi=130)

# Fig 4
from matplotlib.patches import Rectangle
f,ax=plt.subplots(1,2,figsize=(7,2.9),gridspec_kw=dict(width_ratios=[1,1.35])); q=np.load('results/zeta_rule_spec.npz'); col=['#262625','#f4f1e8']
def draw(x0,y0,l,d):
    ax[0].add_patch(Rectangle((x0,y0),l,l,fc=col[d%2],ec='none',lw=0)); yy=y0;k=1
    while l/2**k>.008:
        xx=x0
        for n in range(2**k,2**(k+1)):
            if l/n>.008: draw(xx,yy,l/n,d+1)
            xx+=l/n
        yy+=l/2**k;k+=1
draw(0,0,1,0);ax[0].set_xlim(0,1);ax[0].set_ylim(0,1);ax[0].set_aspect('equal');ax[0].axis('off');ax[0].text(-.06,1.04,'(a)',transform=ax[0].transAxes,fontweight='bold',va='bottom')
ax[1].plot(q['om'],q['P']/q['P'].max(),color=C1)
for g in q['g']:
    if g<44: ax[1].axvline(g,color=MUTED,lw=.8,ls=':')
ax[1].set_xlim(10,44);ax[1].set_ylim(0,1.08);ax[1].set_xlabel(r'frequency in $\ln x$');ax[1].set_ylabel(r'spectrum of $B(x)/\sqrt{x}$');ax[1].text(-.16,1.04,'(b)',transform=ax[1].transAxes,fontweight='bold',va='bottom')
f.tight_layout(w_pad=2);f.savefig('fig/fig4.pdf');f.savefig('fig/fig4.png',dpi=130)

# Fig 5
f,ax=plt.subplots(1,2,figsize=(7,2.6)); q=np.load('results/physics_spec.npz'); z=np.load('results/zeta_rule_spec.npz')['g']
ax[0].plot(q['om'],q['P']/q['P'].max(),color=C1)
for g in z:
    if g<34.9: ax[0].axvline(g,color=MUTED,lw=.8,ls=':')
ax[0].set_xlim(10,34.9);ax[0].set_ylim(0,1.08);ax[0].set_xlabel(r'frequency in $\ln x$');ax[0].set_ylabel(r'spectrum of $x^{3/2}[S_2(x)-6/\pi^2]$',fontsize=8);lab(ax[0],'(a)')
d=np.load('results/physics_drum.npz'); x=d['x']; ax[1].plot(x,d['single']-pi/4*x**2,color=C2,label='single drum'); ax[1].plot(x,d['signed']-1.5/pi*x**2,color=C1,label='signed sum'); ax[1].axhline(0,color=MUTED,lw=.6)
ax[1].set_xlabel('$x$');ax[1].set_ylabel('modes $-$ area term');ax[1].legend(loc='lower left');lab(ax[1],'(b)')
f.tight_layout(w_pad=2);f.savefig('fig/fig5.pdf');f.savefig('fig/fig5.png',dpi=130)
