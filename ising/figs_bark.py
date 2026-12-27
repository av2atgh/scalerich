"""fig4 (jumps without demagnetising field and threshold) and fig5 (scaling in 2D and 3D)"""
import json, re, glob
from collapse import *
from exps import gather
from thr import load
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
plt.rcParams.update({'font.size':10,'axes.labelsize':10.5,'legend.fontsize':8.5,'xtick.labelsize':9,'ytick.labelsize':9,'legend.frameon':False,'font.family':'STIXGeneral','mathtext.fontset':'stix','lines.markersize':4})
SP='/private/tmp/claude-501/s/564898408929/scratchpad/'
lab=lambda x,s: x.set_title(f'({s})',loc='left',fontweight='bold',fontsize=11)
b=json.load(open('results/bark_T0.json')); D=b['dist']; fig,ax=plt.subplots(2,2,figsize=(7.06,6.1)); A,B,C,E=ax.ravel()
for rule,name,col in (('grid','periodic squares','#1b7837'),('side','area-weighted','#b2182b'),('cell','uniform','#2166ac')):
    q=D[f'{rule}_0']; a=np.array(q['a'],float); m=a.mean(); s=np.sort(np.array(q['S'])/m); a=np.sort(a/m)
    A.step(s,1-np.arange(len(s))/len(s),color=col,lw=1.6,label=name); A.plot(a,1-np.arange(len(a))/len(a),color='k',lw=.7,ls=':')
A.set_xscale('log'); A.set_yscale('log'); A.set_xlim(1e-2); A.set_xlabel(r'jump size $S/\langle a\rangle$'); A.set_ylabel('fraction of jumps $\\geq S$, $p=0$'); A.legend(loc='lower left'); lab(A,'a')
T=load(); cs={2:['#fdd0a2','#fdae6b','#f16913','#a63603','#000000'],3:['#c6dbef','#6baed6','#2171b5','#08306b']}
for x,d,s,lim in ((B,2,'b',(.6,1.6)),(C,3,'c',(.2,.8))):
    for i,L in enumerate(sorted(L for (q,L) in T if q==d)):
        c=T[d,L]; k=np.array([u for u in sorted(c) if lim[0]<=u<=lim[1] and (L,u)!=(384,1.0)]); y=[np.mean(c[u]) for u in k]; e=[np.std(c[u])/len(c[u])**.5 for u in k]; x.errorbar(k,y,e,marker='o',color=cs[d][i],label=f'$L={L}$')
    x.axhline(.5,color='k',lw=.6,ls=':'); x.set_xlabel(r'$p/\sigma$'); x.set_ylabel('largest jump $/N_s$'); x.legend(loc='upper left' if d==2 else 'lower right',title=f'$d={d}$'); lab(x,s)
th=json.load(open('results/thr.json'))
for d,m,c in ((2,'o','#a63603'),(3,'s','#2171b5')):
    v=np.array([[int(k.split('_')[1]),q[1],q[3]] for k,q in th.items() if k.startswith(f'{d}_')]); v=v[np.argsort(v[:,0])]; E.errorbar(v[:,0],v[:,1],v[:,2],marker=m,color=c,label=f'$d={d}$')
E.set_xscale('log',base=2); E.set_ylim(0); E.set_xlabel('$L$'); E.set_ylabel(r'$p/\sigma$ at the threshold'); E.legend(loc='center right',bbox_to_anchor=(1,.55)); lab(E,'d')
fig.tight_layout(); fig.savefig('fig4.pdf'); fig.savefig(SP+'f4.png',dpi=85)
fig,ax=plt.subplots(2,2,figsize=(7.06,6.1)); col=['#000000','#54278f','#756bb1','#9e9ac8','#cbc9e2']; nm=[r'$3\times10^{-7}$',r'$10^{-6}$',r'$3\times10^{-6}$',r'$10^{-5}$',r'$3\times10^{-5}$']
X={2:json.load(open('results/exps_d2_a64.json')),3:json.load(open('results/exps_d3_a64.json'))}
for x,d,L,ps,s in ((ax[0,0],2,4096,'2.0','a'),(ax[0,1],3,256,'1.0','b')):
    t0,De=X[d][f'{L}_{ps}'][:2]; z,n=gather(d,L,ps,'64')
    for (k,l,p,e) in curves(z,range(n),1,K):
        i=K.index(k); x.errorbar(np.exp(l)*k**De,np.exp(p)*k**(-t0*De),np.exp(p)*k**(-t0*De)*e,marker='o',color=col[i],lw=1,label=nm[i])
    x.set_xscale('log'); x.set_yscale('log'); x.set_xlabel(r'$(S/\langle a\rangle)\,\delta^{\Delta}$'); x.set_ylabel(r'$P\,\delta^{-\tau\Delta}$'); lab(x,s); x.set_title(f'$d={d}$, $p/\\sigma={float(ps):g}$',fontsize=10)
    x.text(.96,.93,f'$\\tau={t0:.2f}$\n$\\Delta={De:.2f}$',transform=x.transAxes,ha='right',va='top')
ax[0,0].legend(title=r'$\delta$',loc='lower left')
for x,j,yl,s,ref in ((ax[1,0],0,r'$\tau$','c',{2:1.11,3:1.27}),(ax[1,1],1,r'$\Delta$','d',{2:.75,3:.69})):
    for d,m,c,Ls in ((2,'o','#a63603',(2048,4096,8192)),(3,'s','#2171b5',(128,256,384))):
        for L,f in zip(Ls,('w','#fdae6b' if d==2 else '#9ecae1',c)):
            v=np.array([[float(k.split('_')[1]),*q] for k,q in X[d].items() if k.startswith(f'{L}_') and float(k.split('_')[1])>=(.8 if d==2 else .35) and q[2]<.1 and q[3]<.1]); v=v[np.argsort(v[:,0])]
            x.errorbar(v[:,0],v[:,1+j],v[:,3+j],fmt=m,mfc=f,color=c,label=f'$d={d}$, $L={L}$')
        x.axhline(ref[d],color=c,ls='--',lw=.9)
    x.set_xlabel(r'$p/\sigma$'); x.set_ylabel(yl); lab(x,s)
ax[1,0].set_ylim(1.08,1.78); ax[1,0].legend(loc='upper right',fontsize=8,ncol=2,columnspacing=.8,handletextpad=.3)
fig.tight_layout(); fig.savefig('fig5.pdf'); fig.savefig(SP+'f5.png',dpi=85)
