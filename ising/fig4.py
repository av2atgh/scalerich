import numpy as np, json
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
plt.rcParams.update({'font.size':10,'axes.labelsize':10.5,'legend.fontsize':8.5,'xtick.labelsize':9,'ytick.labelsize':9,'legend.frameon':False,'font.family':'STIXGeneral','mathtext.fontset':'stix','lines.markersize':4})
from scipy.stats import ks_2samp, kstest
b=json.load(open('results/bark_T0.json')); D=b['dist']; fig,ax=plt.subplots(2,2,figsize=(7.06,6.2)); A,B,C,E=ax.ravel()
def cc(x): x=np.sort(np.array(x,float)); return x/1024*4, 1-np.arange(len(x))/len(x)
for ax_ in (A,B,C,E): pass
lab=lambda x,s: x.set_title(f'({s})',loc='left',fontweight='bold',fontsize=11)
for rule,name,col in (('grid','periodic squares','#1b7837'),('side','area-weighted','#b2182b'),('cell','uniform pick','#2166ac')):
    q=D[f'{rule}_0']; a=np.array(q['a'],float); m=a.mean(); s=np.sort(np.array(q['S'])/m); a=np.sort(a/m)
    A.step(s,1-np.arange(len(s))/len(s),color=col,lw=1.6,label=name); A.plot(a,1-np.arange(len(a))/len(a),color='k',lw=.7,ls=':')
    print(rule,'KS jumps vs areas',ks_2samp(q['S'],q['a']),'  vs exponential',kstest(np.array(q['S'])/m,'expon').statistic)
A.set_xscale('log'); A.set_yscale('log'); A.set_xlim(1e-2); A.set_xlabel(r'jump size $S/\langle a\rangle$'); A.set_ylabel('fraction of jumps $\\geq S$, $p=0$'); A.legend(loc='lower left'); lab(A,'a')
for r,col in ((0,'#fdae6b'),(.33,'#f16913'),(.5,'#a63603'),(.6,'#000000')):
    q=D[f'side_{r}']; s=np.sort(np.array(q['S'])/np.mean(q['a'])); B.step(s,1-np.arange(len(s))/len(s),color=col,label=f'$p/\\sigma={r}$')
B.set_xscale('log'); B.set_yscale('log'); B.set_xlim(1e-2); B.set_xlabel(r'jump size $S/\langle a\rangle$'); B.set_ylabel('fraction of jumps $\\geq S$'); B.legend(loc='lower left'); lab(B,'b')
for sg,col,m in ((.2,'#c2a5cf','o'),(.3,'#7b3294','s'),(.4,'#40004b','^')):
    v=np.array([x[1:4] for x in b['scan'] if x[0]==sg]); C.errorbar(v[:,0],v[:,1],v[:,2],marker=m,color=col,label=f'$\\sigma={sg}$, $\\ell=32$')
z=json.load(open('results/bark_size.json'))
for l,m in (('16','<'),('64','>')): v=np.array(z[l]); C.errorbar(v[:,0],v[:,1],v[:,2],fmt=m,mfc='w',color='#7b3294',label=f'$\\sigma=0.3$, $\\ell={l}$')
C.set_yscale('log'); C.set_xlabel(r'$p/\sigma$'); C.set_ylabel('domains per jump'); C.legend(loc='upper left'); lab(C,'c')
from bark_2d import fit
for kap,col in (('3e-07','#000000'),('1e-06','#6a51a3'),('3e-06','#9e9ac8'),('1e-05','#c6b9dd')):
    S=np.array(json.load(open('results/demag_p1.0.json'))[kap],float)/64; S=S[S>=1]; b_=np.geomspace(1,4e3,22); h,_=np.histogram(S,b_); c_=np.sqrt(b_[1:]*b_[:-1]); k=h>3
    E.errorbar(c_[k],(h/np.diff(b_)/len(S))[k],(np.sqrt(h)/np.diff(b_)/len(S))[k],marker='o',color=col,label='$\\delta='+{'3e-07':'3\\times10^{-7}','1e-06':'10^{-6}','3e-06':'3\\times10^{-6}','1e-05':'10^{-5}'}[kap]+'$')
g=np.array([2,600.]); E.plot(g,.5*g**-1.11,color='k',ls='--',lw=1,label=r'slope $-1.11$'); E.plot(g,.5*g**-1.33,color='k',ls=':',lw=1,label=r'slope $-1.33$')
E.set_xscale('log'); E.set_yscale('log'); E.set_xlabel(r'jump size $S/\langle a\rangle$'); E.set_ylabel('probability density'); E.legend(loc='lower left'); lab(E,'d')
fig.tight_layout(); fig.savefig('fig4.pdf'); fig.savefig('/private/tmp/claude-501/s/564898408929/scratchpad/f4.png',dpi=80)
z=np.load('results/bark_H0.npz'); fig,E=plt.subplots(figsize=(3.4,2.8))
for T,col in ((1.2,'#4292c6'),(1.9,'#d94801')):
    w=z['w']; k=z[f'k{T}']/z['nt']; ws=np.arange(2,30); m=[(w==u).sum() for u in ws]; y=np.array([k[w==u].mean() if (w==u).sum()>4 else np.nan for u in ws]); g=y>0; E.plot(ws[g],y[g],'o',color=col,label=f'$T={T}$')
E.set_yscale('log'); E.set_xlabel('short side of the domain'); E.set_ylabel('jumps per domain per sweep'); E.legend(); fig.tight_layout(); fig.savefig('fig6.pdf'); fig.savefig('/private/tmp/claude-501/s/564898408929/scratchpad/f6.png',dpi=80)
