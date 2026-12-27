import json, re, glob, numpy as np
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
plt.rcParams.update({'font.size':10,'axes.labelsize':10.5,'legend.fontsize':8.5,'xtick.labelsize':9,'ytick.labelsize':9,'legend.frameon':False,'font.family':'STIXGeneral','mathtext.fontset':'stix','lines.markersize':4})
fig,ax=plt.subplots(2,2,figsize=(7.06,6.0)); lab=lambda x,s: x.set_title(f'({s})',loc='left',fontweight='bold',fontsize=11); C={2:'#a63603',3:'#2171b5'}; M={2:'o',3:'s'}
x=ax[0,0]
for d,f in ((2,'results/nucl2.txt'),(3,'results/nucl3.txt')):
    v=np.array([[float(u) for u in re.findall(r'[\d.]+',l)[2:5]] for l in open(f)]); x.errorbar(v[:,0],v[:,1],v[:,2],marker=M[d],color=C[d],label=f'$d={d}$')
x.set_ylim(-.001); x.set_xlabel(r'$p/\sigma$'); x.set_ylabel('domains reversed by nucleation'); x.legend(loc='upper right'); lab(x,'a')
x=ax[0,1]
for d in (2,3):
    V=json.load(open(f'results/exps_d{d}_a64.json')); B={}
    for k,q in V.items():
        L,p=k.split('_')
        if q[2]<.1 and (p not in B or int(L)>B[p][0]): B[p]=(int(L),q[1]*(2-q[0]),((q[3]*(2-q[0]))**2+(q[1]*q[2])**2)**.5)
    v=np.array(sorted([float(p),*b[1:]] for p,b in B.items() if float(p)>=(.8 if d==2 else .35))); x.errorbar(v[:,0],v[:,1],v[:,2],marker=M[d],color=C[d],label=f'$d={d}$'); x.axhline({2:2/3,3:.5}[d],color=C[d],ls='--',lw=.9)
x.set_xlabel(r'$p/\sigma$'); x.set_ylabel(r'$\Delta(2-\tau)$'); x.legend(loc='lower right'); lab(x,'b')
for x,d,P,s,refs in ((ax[1,0],2,(1.,1.5,2.),'c',((1.26,'--'),(1.,':'))),(ax[1,1],3,(.5,.7,1.,1.5),'d',((.753,'--'),(1.,':')))):
    cs=(['#fdae6b','#f16913','#a63603'] if d==2 else ['#9ecae1','#6baed6','#2171b5','#08306b'])
    for p,c in zip(P,cs):
        F=sorted((int(re.search(r'_L(\d+)_',f)[1]),f) for f in glob.glob(f'results/width_d{d}_L*_{p}.npy')); L=np.array([a for a,_ in F]); y=[];e=[]
        for _,f in F: q=np.sqrt(np.nanmean(np.load(f)[:,1:3,1]**2,1)); y.append(np.sqrt(np.nanmean(q**2))); e.append(np.nanstd(q)/np.isfinite(q).sum()**.5)
        x.errorbar(L,y,e,marker=M[d],color=c,label=f'$p/\\sigma={p:g}$')
    L0=np.array([L[1],L[-1]],float); y0=y[-1]*2.1
    for z,ls in refs: x.plot(L0,y0*(L0/L0[-1])**z,color='k',ls=ls,lw=1,label=f'slope {z:g}')
    x.set_xscale('log',base=2); x.set_yscale('log'); x.set_xlabel('$L$'); x.set_ylabel('width of the front'); x.legend(loc='lower right'); lab(x,s); x.set_title(f'$d={d}$',fontsize=10)
fig.tight_layout(); fig.savefig('fig7.pdf'); fig.savefig('/private/tmp/claude-501/s/564898408929/scratchpad/f7.png',dpi=85)
