"""Jump statistics against p at fixed cell area. usage: scan_jumps.py d L a kind p samples delta*N_sites [sigma]"""
import sys, json, time; from jumps import *
d,L,a=map(int,sys.argv[1:4]); kind=sys.argv[4]; p=float(sys.argv[5]); ns=int(sys.argv[6]); dn=float(sys.argv[7]); sg=float(sys.argv[8]) if len(sys.argv)>8 else .3; n=L**d; t=time.time(); X=[];ex=[]
for sd in range(ns):
    S,g,c,b,M,H=run(cells(L,a,sd,d,kind),p,sg,dn/n,sd); X.append(np.c_[S,g,c,b,M,H]); m=M/n; ex.append((np.interp(.25,m,H-dn*m),np.interp(.75,m,H-dn*m),b.sum()/g.sum()))
X=np.concatenate(X); mid=X[(X[:,4]>.1*n)&(X[:,4]<.9*n)]; S=np.abs(mid[:,0]); g=mid[:,1]; big=mid[g>a/4]; ex=np.array(ex).mean(0)
r=dict(d=d,L=L,a=a,kind=kind,p=p,dn=dn,jumps=len(mid),mean=float((g**2).sum()/g.sum()/a),max=float(g.max()/a),share1=float(g[mid[:,2]<=1].sum()/g.sum()),share3=float(g[mid[:,2]<=3].sum()/g.sum()),cells=float((mid[:,2]*g).sum()/g.sum()),back=float(ex[2]),Heff25=float(ex[0]),Heff75=float(ex[1]))
hist=np.histogram(g,np.logspace(0,7,43))[0]; r['hist']=hist.tolist(); json.dump(r,open(f'results/jumps_d{d}_L{L}_a{a}_{kind}_p{p}_dn{dn}_sg{sg}.json','w'))
print(f"d{d} L{L} {kind:4s} p={p:5.2f} dn={dn} sg={sg} jumps {r['jumps']:6d}  size/cell: weighted mean {r['mean']:.2f} max {r['max']:.1f}  cells touched {r['cells']:.1f}  share of flips in 1-cell jumps {r['share1']:.2f}, <=3 {r['share3']:.2f}  back-flips {r['back']:.4f}  Heff(1/4) {r['Heff25']:.2f} Heff(3/4) {r['Heff75']:.2f}  {time.time()-t:.0f}s",flush=True)
