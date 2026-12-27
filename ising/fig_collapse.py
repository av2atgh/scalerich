import json
from collapse import *
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
plt.rcParams.update({'font.size':10,'axes.labelsize':10.5,'legend.fontsize':8.5,'xtick.labelsize':9,'ytick.labelsize':9,'legend.frameon':False,'font.family':'STIXGeneral','mathtext.fontset':'stix','lines.markersize':4})
Q=json.load(open('results/collapse.json')); fig,ax=plt.subplots(2,2,figsize=(7.06,6.2)); col=['#000000','#54278f','#756bb1','#9e9ac8','#cbc9e2']
nm=[r'$3\times10^{-7}$',r'$10^{-6}$',r'$3\times10^{-6}$',r'$10^{-5}$',r'$3\times10^{-5}$']
for x,tag,s,t in ((ax[0,0],'side_1.0_2048','a',r'area-weighted, $p/\sigma=1$'),(ax[0,1],'side_2.0_2048','b',r'area-weighted, $p/\sigma=2$'),(ax[1,0],'angle_2.0_2048','c',r'scale-rich, $p/\sigma=2$')):
    z=np.load(f'results/col_{tag}.npz'); t0,D=Q[tag][:2]
    for (k,l,p,e) in curves(z,range(int(z['ns'])),1,K):
        i=K.index(k); x.errorbar(np.exp(l)*k**D,np.exp(p)*k**(-t0*D),np.exp(p)*k**(-t0*D)*e,marker='o',color=col[i],lw=1,label=nm[i])
    x.set_xscale('log'); x.set_yscale('log'); x.set_xlabel(r'$(S/\langle a\rangle)\,\delta^{\Delta}$'); x.set_ylabel(r'$P\,\delta^{-\tau\Delta}$'); x.set_title(f'({s})',loc='left',fontweight='bold',fontsize=11); x.set_title(t,fontsize=10)
    x.text(.96,.93,f'$\\tau={t0:.2f}$\n$\\Delta={D:.2f}$',transform=x.transAxes,ha='right',va='top')
ax[0,0].legend(title=r'$\delta$',loc='lower left')
x=ax[1,1]
for r,m,c,n in (('side','o','#b2182b','area-weighted'),('cell','s','#2166ac','uniform'),('sr','D','#7f7f7f','random axis'),('angle','^','#1b7837','scale-rich')):
    v=np.array([[float(k.split('_')[1]),*q] for k,q in Q.items() if k.startswith(r+'_') and k not in ('angle_1.0_2048','side_2.5_2048','side_3.0_2048')]); j={'side':0,'cell':-.05,'sr':.05,'angle':.1}[r]
    x.errorbar(v[:,0]+j,v[:,1],v[:,3],fmt=m,color=c,label=n); x.errorbar(v[:,0]+j,v[:,2],v[:,4],fmt=m,mfc='w',color=c)
x.axhline(1.11,color='k',ls='--',lw=.8); x.axhline(.75,color='k',ls='--',lw=.8); x.set_xlabel(r'$p/\sigma$'); x.set_ylabel(r'$\tau$ (filled), $\Delta$ (open)'); x.legend(loc='center',bbox_to_anchor=(.55,.42),ncol=2); x.set_title('(d)',loc='left',fontweight='bold',fontsize=11)
fig.tight_layout(); fig.savefig('fig5.pdf'); fig.savefig('/private/tmp/claude-501/s/564898408929/scratchpad/f5.png',dpi=85)
