"""Figures of manuscript.tex (fig1-3.pdf). Needs results/*."""
import numpy as np, json, os, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from fss import *; from analyze import fits, load
from shapes_drift import run as shape
plt.rcParams.update({'font.size':10,'axes.labelsize':10.5,'legend.fontsize':8.5,'xtick.labelsize':9,'ytick.labelsize':9,'legend.frameon':False,'font.family':'STIXGeneral','mathtext.fontset':'stix','lines.markersize':4})
W=7.06; KC=json.load(open('results/kc.json'))['side']; blues={8:'#9ecae1',16:'#4292c6',32:'#2171b5',64:'#08306b'}; cR={8:'#fdd0a2',16:'#fdae6b',32:'#f16913',64:'#d94801',128:'#8c2d04',256:'#000000'}
def lab(ax,s,t=''): ax.set_title(f'({s})',loc='left',fontweight='bold',fontsize=11); ax.set_title(t,fontsize=10)
def boot(A,x,R,f,n=100): return np.std([f(fits(A,x,R,np.random.default_rng(r))) for r in range(n)],0)

# ---------- Fig 1: model and stationarity
fig,ax=plt.subplots(2,2,figsize=(W,6.7)); a,b,c,d=ax.ravel()
L=384; l=48; q=partition(L,64,'side',7); I,J,w=bonds(q); g=np.where(w,.5/l,1.)
for x,T,s0 in ((a,1.8,3),(b,.9,3)):
    s=np.ones(L*L,np.int8); mc(L*L,I,J,g,1/T,np.full(L*L,1/L**2),phases(np.zeros(L*L),np.zeros(L*L)),s,400,1,s0)
    x.imshow(s.reshape(L,L),cmap='gray_r',vmin=-1.6,vmax=2.4,interpolation='nearest')
    for k,f in ((0,x.hlines),(1,x.vlines)):
        e=np.argwhere(np.diff(q,axis=k)!=0); f(e[:,k]+.5,e[:,1-k]-.5,e[:,1-k]+.5,color='#d6604d',lw=.8)
    x.set_xticks([]); x.set_yticks([])
lab(a,'a','$T_2<T<T_1$'); lab(b,'b','$T<T_2$')
Ts=[64,256,1024,4096,16384]
for rule,name,col,m in (('random','random axis','#2166ac','s'),('side','side-proportional axis','#b2182b','o')):
    Y=[np.mean([shape(T,rule,np.random.default_rng(i))[0] for i in range(max(4,min(60,40000//T)))]) for T in Ts]; c.plot(Ts,Y,marker=m,color=col,label=name)
V=json.load(open('results/wallcorr.json'))
for rule,name,col,m in (('sr','random axis','#2166ac','s'),('side','side-proportional axis','#b2182b','o')):
    r=np.array(V['r']); v=np.array(V[rule])*r**2; d.plot(r/8,v,marker=m,color=col,label=name)
c.set_xscale('log'); c.set_xlabel('number of domains $N$'); c.set_ylabel(r'wall length per domain / $\ell$'); c.legend(loc='upper left'); lab(c,'c')
d.set_xscale('log'); d.set_xlabel(r'window size $r/\ell$'); d.set_ylabel(r'$r^2\,{\rm var}(\rho_r)$'); d.legend(loc='upper left'); lab(d,'d')
fig.tight_layout(); fig.savefig('fig1.pdf'); fig.savefig('/private/tmp/claude-501/s/564898408929/scratchpad/f1.png',dpi=80)

# ---------- Fig 2: phase diagram and specific heat
fig,(a,b)=plt.subplots(1,2,figsize=(W,3.3)); T=np.linspace(.3,TC0-1e-4,400); y=KC*T/m1sq(T); k=y<4.6
a.plot(y[k],T[k],color='#b2182b',lw=1.6,label=r'$T_2$, $\ell\to\infty$'); a.axhline(TC0,color='k',lw=1.2,ls='--',label=r'$T_1$, $\ell\to\infty$')
for l,m in ((8,'o'),(16,'s')):
    z=json.load(open(f'results/phase_l{l}.json')); X=[float(u) for u in z]; a.errorbar(X,[z[u][0] for u in z],[z[u][1] for u in z],fmt=m,color=blues[l],label=f'$\\ell={l}$')
a.set_xlim(0,4.6); a.set_ylim(0,2.6); a.set_xlabel(r'$p\ell$'); a.set_ylabel('$T/J$'); a.legend(loc='lower right')
a.text(2.3,2.38,'paramagnet',ha='center'); a.text(.05,1.97,'ordered domains,\nno net moment',fontsize=7.5); a.text(2.1,1.05,'ferromagnet',ha='center'); lab(a,'a')
for l in (8,16,32,64):
    for R,ls,mf in ((8,'--','w'),)+(((16,'-',None),) if l<32 else ()):
        f=f'results/cpeak_l{l}_R{R}.npz'
        if os.path.exists(f): z=np.load(f); b.plot(z['T'],z['C'].mean(0),ls,marker='o',mfc=mf or blues[l],color=blues[l],label=f'$\\ell={l}$' if R==8 else None)
b.axvline(TC0,color='k',lw=.8,ls=':'); b.set_xlabel('$T/J$'); b.set_ylabel('specific heat per spin'); b.legend(loc='upper left'); lab(b,'b')
fig.tight_layout(); fig.savefig('fig2.pdf'); fig.savefig('/private/tmp/claude-501/s/564898408929/scratchpad/f2.png',dpi=80)

# ---------- Fig 3: finite-size scaling at T2
fig,ax=plt.subplots(2,2,figsize=(W,6.2)); a,b,c,d=ax.ravel(); Rs=[R for R in cR if load('side',R)]
KF,BF=json.load(open('results/fsscollapse.json'))['both_log_32'][0]; P=[[],[]]
for R in Rs:
    A,x=load('side',R); o=np.array([observables(A[i],R) for i in range(len(x))]); e=np.std([[observables(A[i][np.random.default_rng(r).integers(0,A.shape[1],A.shape[1])],R)[:2] for i in range(len(x))] for r in range(100)],0)
    u=(x-KF)*R*(1+BF*np.log(R))**-.5
    for j_,ax_ in ((1,a),(0,b)):
        ax_.errorbar(u,o[:,j_],e[:,j_],fmt='o',mfc='w' if R<32 else cR[R],color=cR[R],label=str(R),zorder=3)
        if R>=32: P[1-j_]+=list(zip(u,np.log(o[:,1]) if j_==1 else o[:,0],e[:,1]/o[:,1] if j_==1 else e[:,0]))
for ax_,q,g_ in ((a,np.array(P[0]),np.exp),(b,np.array(P[1]),lambda v:v)):
    g=np.linspace(q[:,0].min(),q[:,0].max(),100); ax_.plot(g,g_(np.polyval(np.polyfit(q[:,0],q[:,1],3,w=1/q[:,2]),g)),color='.6',lw=1,zorder=1)
a.set_yscale('log'); a.set_yticks([.5,1,1.5],['0.5','1.0','1.5']); a.minorticks_off(); a.axhline(.9050,color='k',lw=.8,ls=':'); b.axhline(.6107,color='k',lw=.8,ls=':')
for ax_ in (a,b): ax_.set_xlabel(r'$(\kappa-\kappa_c)(L/\ell)\,[1+B\ln(L/\ell)]^{-1/2}$')
a.set_ylabel(r'$\xi/L$'); b.set_ylabel('Binder cumulant $U$'); a.legend(title=r'$L/\ell$',loc='upper left',ncol=2); lab(a,'a'); lab(b,'b')
S={'side':('recursive partition','#b2182b','o',KC),'rbim':('uncorrelated couplings','#2166ac','s',.5190),'full8':(r'spins, $\ell=8$','#1b7837','^',None)}
res={}
for kind,(name,col,m,x0) in S.items():
    if kind=='full8': continue
    X=[];D=[];De=[];C=[];Ce=[]
    for R in (8,16,32,64,128,256):
        q=load(kind,R)
        if not q: continue
        A,x=q; f=lambda z:np.array([np.exp(np.polyval(z[0][4],x0-z[1]))/R,np.polyval(z[0][6],x0-z[1])]); v=f(fits(A,x,R,None)); e=boot(A,x,R,f)
        X.append(R); D.append(v[0]*x0); De.append(e[0]*x0); C.append(v[1]); Ce.append(e[1])
    X,D,De,C,Ce=map(np.array,(X,D,De,C,Ce)); res[kind]=dict(R=X.tolist(),D=D.tolist(),De=De.tolist(),C=C.tolist(),Ce=Ce.tolist())
    k=X>=16
    p1=np.polyfit(np.log(X[k]),D[k]**-2.,1,w=D[k]**3/(2*De[k])); g=np.geomspace(8,300,50)
    pw=np.polyfit(np.log(X[k]),np.log(D[k]),1,w=D[k]/De[k])
    chi=(((D[k]-np.polyval(p1,np.log(X[k]))**-.5)/De[k])**2).sum(); chp=(((D[k]-np.exp(np.polyval(pw,np.log(X[k]))))/De[k])**2).sum()
    print(kind,'slope/L log-law chi2',chi.round(2),'power chi2',chp.round(2),'1/nu power',1+pw[0],'dof',k.sum()-2,D.round(4),De.round(4)); print('   C',C.round(4),Ce.round(4))
    c.errorbar(X,D,De,fmt=m,color=col,label=name); c.plot(g,np.polyval(p1,np.log(g))**-.5,color=col,lw=1)
    d.errorbar(X,C,Ce,fmt=m,color=col,label=name)
json.dump(res,open('results/logs.json','w'))
c.set_xscale('log',base=2); d.set_xscale('log',base=2)
c.set_xlabel(r'$L/\ell$'); c.set_ylabel(r'$(\ell/L)\,\kappa\,\partial_\kappa(\xi/L)$ at $\kappa_c$'); d.set_xlabel(r'$L/\ell$'); d.set_ylabel('specific heat per superspin at $\\kappa_c$'); c.legend(); d.legend(); lab(c,'c'); lab(d,'d')
fig.tight_layout(); fig.savefig('fig3.pdf'); fig.savefig('/private/tmp/claude-501/s/564898408929/scratchpad/f3.png',dpi=80)
