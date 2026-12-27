"""Figure: what separates the partition from scattered weak bonds (data: tell.py)"""
import json,numpy as np
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
plt.rcParams.update({'font.size':10,'axes.labelsize':10.5,'legend.fontsize':8.5,'xtick.labelsize':9,'ytick.labelsize':9,'legend.frameon':False,'font.family':'STIXGeneral','mathtext.fontset':'stix','lines.markersize':4})
fig,ax=plt.subplots(2,2,figsize=(7.06,5.8)); C={'2':'#a63603','3':'#2171b5'}; M={'2':'o','3':'s'}; N={'side':'partition','scatter':'scattered'}
D=lambda m,k: json.load(open(f'results/tell_{m}_{k}.json')); lab=lambda x,s: x.set_title(f'({s})',loc='left',fontweight='bold',fontsize=11)
for x,j,s,yl in ((ax[0,0],0,'a','jump boundary on weak bonds'),(ax[0,1],1,'b',r'jumps with $S<\langle a\rangle/4$')):
    for d in '23':
        for k in N:
            z=D(d,k); u=np.array([float(q) for q in z]); v=np.array([[q[0][j],q[1][j]] for q in z.values()]); x.errorbar(u,v[:,0],v[:,1],marker=M[d],color=C[d],ls='-' if k=='side' else '--',mfc=C[d] if k=='side' else 'w',lw=1.1,label=f'{N[k]}, $d={d}$')
        if j==0: x.axhline(list(z.values())[0][0][2],color=C[d],ls=':',lw=.9)
    x.set_xlabel(r'$p/\sigma$'); x.set_ylabel(yl); x.set_ylim(-.03,1.04); lab(x,s)
ax[0,1].legend(loc='upper right')
cc={'0.3':'#74a9cf','2':'#5e3c99'}
for x,j,s,yl in ((ax[1,0],0,'c','boundary found in both cycles'),(ax[1,1],1,'d','correlation of the signals')):
    for g in cc:
        for k in N:
            v=np.array([[float(q.split(':')[1]),w[0][j],w[1][j]] for q,w in D('rep',k).items() if q.split(':')[0]==g]); x.errorbar(v[:,0],v[:,1],v[:,2],marker='o',color=cc[g],ls='-' if k=='side' else '--',mfc=cc[g] if k=='side' else 'w',lw=1.1,label=f'{N[k]}, $p/\\sigma={g}$')
    x.set_xscale('log'); x.set_xlabel('renewed share of the random-field variance'); x.set_ylabel(yl); x.set_ylim(-.05,1.04); lab(x,s)
ax[1,1].legend(loc='upper right')
fig.tight_layout(); fig.savefig('fig8.pdf'); fig.savefig('/private/tmp/claude-501/s/564898408929/scratchpad/f8.png',dpi=90)
