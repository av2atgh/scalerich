"""fig6.pdf: jumps without random field at two temperatures (data: bark_H0.py)"""
import numpy as np
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
plt.rcParams.update({'font.size':10,'axes.labelsize':10.5,'legend.fontsize':8.5,'xtick.labelsize':9,'ytick.labelsize':9,'legend.frameon':False,'font.family':'STIXGeneral','mathtext.fontset':'stix','lines.markersize':4})
z=np.load('results/bark_H0.npz'); fig,E=plt.subplots(figsize=(3.4,2.8))
for T,col in ((1.2,'#4292c6'),(1.9,'#d94801')):
    w=z['w']; k=z[f'k{T}']/z['nt']; ws=np.arange(2,30); m=[(w==u).sum() for u in ws]; y=np.array([k[w==u].mean() if (w==u).sum()>4 else np.nan for u in ws]); g=y>0; E.plot(ws[g],y[g],'o',color=col,label=f'$T={T}$')
E.set_yscale('log'); E.set_xlabel('short side of the domain'); E.set_ylabel('jumps per domain per sweep'); E.legend(); fig.tight_layout(); fig.savefig('fig6.pdf')
