import numpy as np, json, heapq, math
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
from laws import beta
C1,C2,C3,INK,MUTED='#2a78d6','#eb6834','#1baf7a','#262625','#8a8980'; L2=math.log(2); W=2*math.pi/L2
plt.rcParams.update({'font.size':8.5,'axes.linewidth':.6,'axes.spines.top':False,'axes.spines.right':False,'legend.frameon':False,'legend.fontsize':7.5,'lines.linewidth':1.3,'font.family':'serif','mathtext.fontset':'cm','text.color':INK,'axes.labelcolor':INK})
def lab(ax,s,x=-.16): ax.text(x,1.04,s,transform=ax.transAxes,fontweight='bold',va='bottom')
def save(f,n): f.savefig('fig/%s.pdf'%n); f.savefig('fig/%s.png'%n,dpi=130)
# Fig 1 snapshots
f,ax=plt.subplots(1,3,figsize=(7,2.55)); cm=matplotlib.colors.LinearSegmentedColormap.from_list('b',['#1c4f8f','#e8f0fa'])
for A,s,l in zip(ax,(.02,.055,.12),('(a)','(b)','(c)')):
    rng=np.random.default_rng(4); a=(1/(4*s*s)-1)/2; st=[(0,0,2**.25,2**-.25)]; done=[]; x=360
    while st:
        x0,y0,w,h=st.pop()
        if w*h*x<1: done.append((x0,y0,w,h)); continue
        u=rng.beta(a,a); st+= [(x0,y0,w*u,h),(x0+w*u,y0,w*(1-u),h)] if w>=h else [(x0,y0,w,h*u),(x0,y0+h*u,w,h*(1-u))]
    for q in done: A.add_patch(Rectangle(q[:2],q[2],q[3],fc=cm((q[2]*q[3]*x-.35)/.65),ec='w',lw=.35))
    A.set_xlim(0,2**.25);A.set_ylim(0,2**-.25);A.set_aspect('equal');A.axis('off');A.set_title(r'%s  $\sigma=%g$'%(l,s),fontsize=9,loc='left')
f.tight_layout(w_pad=1);save(f,'fig1')
# Fig 2
R=json.load(open('results/laws.json'));sg=np.array(R['sg']);f,ax=plt.subplots(1,2,figsize=(7,2.9))
for d,c in ((1,C1),(2,C2),(3,C3)):
    for n,ls in (('beta','-'),('uniform',':')): ax[0].plot(sg,(np.array(R['curves'][n])+d-1)/d,ls,color=c,lw=1.3)
    ax[0].plot(sg,1-8*math.pi**2*sg**2/L2**3/d,color=MUTED,lw=.8); sc=d**.5*R['formula']; ax[0].plot([sc],[.5],'o',ms=5,color=c,mec='w',mew=.8)
h=[plt.Line2D([],[],color=c,lw=1.5) for c in (C1,C2,C3)]+[plt.Line2D([],[],color=MUTED,lw=.8),plt.Line2D([],[],color=INK,ls='-'),plt.Line2D([],[],color=INK,ls=':')]
ax[0].legend(h,['counts','orientations, $d=2$','orientations, $d=3$','small-noise formula','Beta law','uniform law'],loc='lower left',fontsize=7); ax[0].axhline(.5,color=MUTED,lw=.8,ls='--');ax[0].set_ylim(-.9,1.02);ax[0].set_xlim(.015,.1)
ax[0].set_xlabel(r'split noise $\sigma$');ax[0].set_ylabel(r'real part of the leading root');lab(ax[0],'(a)')
B=json.load(open('../results/sim_d.json'));S=json.load(open('results/sim.json'));ss=np.linspace(.02,.11,50);be=np.array([beta('beta',s)[1] for s in ss])
for d,k,c,mk,t in ((2,'expN',C1,'o','$N$'),(2,'expD',C2,'s','$D$, $d=2$'),(3,'expD',C3,'^','$D$, $d=3$')):
    o=[v for v in B.values() if v['d']==d]; ax[1].plot([1/(2*math.sqrt(2*v['a']+1)) for v in o],[v[k] for v in o],mk,ms=4.5,color=c,label=t); q=1 if k=='expN' else d; ax[1].plot(ss,np.maximum(1,2*(be+q-1)/q),color=c,lw=1)
for l,fs in (('normal','none'),('uniform','none')):
    for k,c,mk in (('expN',C1,'o'),('expD',C2,'s')):
        o=[v for kk,v in S.items() if kk.startswith('A_'+l)]; ax[1].plot([v['s'] for v in o],[v[k] for v in o],mk if l=='normal' else 'x',ms=5.5 if l=='normal' else 4.5,mfc='none',color=c,mew=.9)
ax[1].plot([],[],'o',mfc='none',color=MUTED,ms=5.5,label='normal law');ax[1].plot([],[],'x',color=MUTED,ms=4.5,label='uniform law')
ax[1].set_xlim(.018,.112);ax[1].set_xlabel(r'split noise $\sigma$');ax[1].set_ylabel('variance exponent');ax[1].legend(loc='upper right');lab(ax[1],'(b)');f.tight_layout(w_pad=2);save(f,'fig2')
# Fig 3
f,ax=plt.subplots(1,2,figsize=(7,2.7)); ta=[0,.1,.2,.4]; b=B['2_200']; tt=np.linspace(0,.45,100)
for k,c,mk,w,t in (('vN',C1,'o',W,'$N$'),('vD',C2,'s',W/2,'$D$')):
    v=[b[k][-1]]+[S['B_beta_0.025_lognormal_%g'%z][k][-1] for z in ta[1:]]; ax[0].plot(ta,np.array(v)/v[0],mk,ms=5,color=c,label=t); ax[0].plot(tt,np.exp(-(w*tt)**2),color=c,lw=1)
ax[0].set_yscale('log');ax[0].set_ylim(.015,1.6);ax[0].set_xlabel(r'threshold noise $\tau$');ax[0].set_ylabel('variance relative to $\\tau=0$');ax[0].legend(loc='upper right');lab(ax[0],'(a)')
P=json.load(open('../results/poly2.json')); un=np.load('../results/poly_uniform.npz');m=16
for nm,c,mk,t in (('balanced',C2,'s',r'centroid, long axis, $\sigma=0.022$'),('centroid',C3,'^',r'centroid, random angle, $\sigma=0.031$')):
    vw=np.array(P[nm]['vw']);ax[1].plot(2.**(np.arange(6,6+len(vw))+.5),vw,mk+'-',ms=4.5,lw=1,color=c,label=t)
q=un['var']/un['x'];w=[np.nanmean(q[k*m:(k+1)*m]) for k in range(5,15)];ax[1].plot(2.**(np.arange(5,15)+.5),w,'o-',ms=4.5,lw=1,color=C1,label='uniform point')
ax[1].set_xscale('log');ax[1].set_yscale('log');ax[1].set_ylim(.03,5e4);ax[1].set_xlabel('$x$');ax[1].set_ylabel('Var$\\,N(x)/x$');ax[1].legend(loc='upper left');lab(ax[1],'(b)');f.tight_layout(w_pad=2);save(f,'fig3')
# Fig 4 measurement in the meristem (Willis et al. data)
M=json.load(open('results/meristem_div.json'))['D']; fa=np.array([r['fa'] for r in M]); f=np.concatenate([fa,1-fa]); sm=.0951
fig,ax=plt.subplots(1,2,figsize=(7,2.8)); bins=np.linspace(.1,.9,41); ax[0].hist(f,bins=bins,density=True,color='#c9d6e8',ec='w',lw=.4,label='meristem divisions')
xx=np.linspace(.1,.9,400)
for s,c,ls,t in ((.0459,C1,'-',r'$\sigma_c$, counts (0.046)'),(.0649,C2,'--',r'$\sigma_c$, orientations, $d=2$ (0.065)'),(sm,INK,':',r'$\sigma$ measured (0.095)')): ax[0].plot(xx,np.exp(-(xx-.5)**2/2/s**2)/s/math.sqrt(2*math.pi),ls,color=c,lw=1.3,label=t)
ax[0].set_xlabel('area fraction of a daughter');ax[0].set_ylabel('probability density');ax[0].set_ylim(0,12.5);ax[0].set_xlim(.1,.9);ax[0].legend(loc='upper left',fontsize=7);lab(ax[0],'(a)')
asp=np.array([r['asp'] for r in M]);an=np.array([r['angm'] for r in M]); bx=[1,1.15,1.3,1.5,3]
for i,(lo,hi) in enumerate(zip(bx[:-1],bx[1:])):
    q=(asp>=lo)&(asp<hi); m=np.median(asp[q]); a1,a2,a3=np.percentile(an[q],[25,50,75]); ax[1].plot([m,m],[a1,a3],color=C1,lw=2,solid_capstyle='butt'); ax[1].plot([m],[a2],'o',ms=6,color=C1,mec='w',mew=.8); ax[1].text(m+.015,a3+1.5,'$n=%d$'%q.sum(),fontsize=7,ha='left')
ax[1].axhline(45,color=MUTED,lw=.9,ls=':'); ax[1].text(1.95,46.5,'random',fontsize=7,ha='right',color=INK); ax[1].set_xlim(1,2);ax[1].set_ylim(0,70);ax[1].set_xlabel('aspect ratio of the mother');ax[1].set_ylabel('angle to the long axis (deg)');lab(ax[1],'(b)');fig.tight_layout(w_pad=2);save(fig,'fig4')

# Fig 5 parcels
p=json.load(open('results/parcels.json'));C=np.array(p['C']);lo=np.array(p['lo']);hi=np.array(p['hi']);k=np.array(p['K']);ac=640/2**(k+1);m=slice(0,6)
f,ax=plt.subplots(1,2,figsize=(7,2.8))
for j,c,mk,t in ((0,C2,'s',r'$C_{\rm side}$'),(1,C1,'o',r'$C_{\rm area}$')):
    ax[0].errorbar(ac[m],C[m,j],[C[m,j]-lo[m,j],hi[m,j]-C[m,j]],fmt=mk+'-',ms=4.5,lw=1,color=c,label=t,elinewidth=.8)
ax[0].plot(ac[m],C[m,0]**2,'--',color=MUTED,lw=1.2,label=r'$C_{\rm side}^2$, theory for $C_{\rm area}$')
ax[0].set_xscale('log');ax[0].invert_xaxis();ax[0].set_xticks([80,40,20,10,5,2.5],['80','40','20','10','5','2.5']);ax[0].minorticks_off();ax[0].set_xlabel('parcel area (acres, centre of window)');ax[0].set_ylabel('coherence');ax[0].set_ylim(0,1.02);ax[0].legend(loc='upper right');lab(ax[0],'(a)')
e=np.array(p['edges']);ax[1].stairs(p['hist'],e,color=C2,fill=True,alpha=.35,label='parcels, 10-40 acres');x=np.linspace(-.5,.5,400);s2=-2*np.log(p['C1'])/(2*np.pi)**2;ax[1].plot(x,sum(np.exp(-(x-q)**2/2/s2)/np.sqrt(2*np.pi*s2) for q in (-1,0,1)),color=INK,lw=1.1,label='normal, same $C_{\\rm side}$')
ax[1].set_xlabel(r'phase of $\log_2\ell$');ax[1].set_ylabel('density');ax[1].legend(loc='upper right');lab(ax[1],'(b)');f.tight_layout(w_pad=2);save(f,'fig5')

# Fig 6 index pages (third-party R-tree code)
J=json.load(open('results/index_runs.json'));f,ax=plt.subplots(1,3,figsize=(7.1,2.55))
for c,col in (('62',C1),('254',C2)):
    s=J['series'][c];ax[0].plot(s['x'],s['y'],'.',ms=2.5,color=col,alpha=.55,label='$b=%s$'%c);ax[0].plot(s['x'],s['line'],color=INK,lw=.7)
ax[0].set_xscale('log');ax[0].set_xticks([2,8,32],['2','8','32']);ax[0].minorticks_off();ax[0].set_xlabel('keys relative to the start, $n/n_0$');ax[0].set_ylabel('pages $\\times\\,b/n$');ax[0].set_ylim(1.1,1.95);ax[0].legend(loc='upper right',markerscale=3,ncol=2,columnspacing=.8,handletextpad=.1);lab(ax[0],'(a)',-.28)
T=J['t12'];sel=[(0.5,C1,'o','even'),(.45,C2,'s','$m=0.45$'),(.4,C3,'^','$m=0.4$')]
import sys;sys.path.insert(0,'indexes');from predict import root
bb=np.unique(np.round(np.geomspace(32,560,24)).astype(int))
for m,col,mk,t in sel:
    o=[r for r in T if r['m']==m];b2=bb if m==.5 else bb[(bb>=100)&(bb<=300)];k=[1-root(int(q),m).real for q in b2];ax[1].plot(b2,k,color=col,lw=1)
    ax[1].errorbar([r['cap'] for r in o],[r['k'] for r in o],[r['sd'] for r in o],fmt=mk,ms=4.5,color=col,elinewidth=.8,label=t)
ax[1].axhline(.5,color=MUTED,ls='--',lw=.8);ax[1].set_xscale('log');ax[1].set_yscale('log');ax[1].set_xticks([40,100,250,500],['40','100','250','500']);ax[1].set_yticks([.1,.2,.5,1,2],['0.1','0.2','0.5','1','2']);ax[1].minorticks_off();ax[1].set_xlabel('page capacity $b$');ax[1].set_ylabel('decay rate $\\kappa$');ax[1].set_ylim(.09,2.6);ax[1].legend(loc='lower left',fontsize=6.5);lab(ax[1],'(b)',-.28)
t=J['t3'];cx=np.array(t['cap'])
for key,col,mk,dx,lb in (('N',C1,'o',.97,'$N$'),('D',C2,'s',1.03,'$D$')):
    mv,ml,mh=[np.array(t['m'+key+z]) for z in ('','_lo','_hi')];ax[2].fill_between(cx,ml,mh,color=col,alpha=.18,lw=0);ax[2].plot(cx,mv,color=col,lw=1)
    for q,z in (('60','none'),('_new',col)):
        v=[t[key+q]] ;
        i=[k for k in range(3) if t[key+q][k] is not None];y=np.array([t[key+q][k] for k in i]);l=np.array([t[key+q+'_lo'][k] for k in i]);h=np.array([t[key+q+'_hi'][k] for k in i])
        ax[2].errorbar(cx[i]*(dx if q=='60' else dx*1.07),y,[y-l,h-y],fmt=mk,ms=4.5,mfc='w' if q=='60' else col,color=col,elinewidth=.8,label=lb if q!='60' else None)
ax[2].axhline(1,color=MUTED,ls='--',lw=.8);ax[2].set_xscale('log');ax[2].set_xticks([30,94,190],['30','94','190']);ax[2].minorticks_off();ax[2].set_xlabel('page capacity $b$');ax[2].set_ylabel('variance exponent');ax[2].set_ylim(.75,1.8);ax[2].legend(loc='upper left');lab(ax[2],'(c)',-.28)
f.tight_layout(w_pad=1.2);save(f,'fig6')
