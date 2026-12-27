"""Figure: jump boundaries on weak bonds, partition against scattered weak bonds (data: tell.py)"""
import json,numpy as np
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
plt.rcParams.update({'font.size':10,'axes.labelsize':10.5,'legend.fontsize':8.5,'xtick.labelsize':9,'ytick.labelsize':9,'legend.frameon':False,'font.family':'STIXGeneral','mathtext.fontset':'stix','lines.markersize':4})
fig,x=plt.subplots(figsize=(3.4,3.1)); C={'2':'#a63603','3':'#2171b5'}; M={'2':'o','3':'s'}; N={'side':'partition','scatter':'scattered'}
for d in '23':
    for k in N:
        z=json.load(open(f'results/tell_{d}_{k}.json')); u=np.array([float(q) for q in z]); v=np.array([[q[0][0],q[1][0]] for q in z.values()])
        x.errorbar(u,v[:,0],v[:,1],marker=M[d],color=C[d],ls='-' if k=='side' else '--',mfc=C[d] if k=='side' else 'w',lw=1.1,label=f'{N[k]}, $d={d}$')
    x.axhline(list(z.values())[0][0][2],color=C[d],ls=':',lw=.9)
x.set_xlabel(r'$p/\sigma$'); x.set_ylabel('jump boundary on weak bonds'); x.set_ylim(0,1.04); x.legend(loc='lower center',bbox_to_anchor=(.46,1.0),ncol=2,handlelength=1.8,columnspacing=1.2)
fig.tight_layout(); fig.savefig('fig8.pdf'); fig.savefig('/private/tmp/claude-501/s/564898408929/scratchpad/f8.png',dpi=110)
