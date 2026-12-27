"""T=0 jumps: mean domains per jump vs p/sigma; size distributions. bark_scan.py -> results/bark_T0.json"""
import json
from barkhausen import *
out={'scan':[], 'dist':{}}
for sg in (.2,.3,.4):
    for r in (0,.1,.2,.3,.4,.5,.6,.7,.8,1.):
        R=[sample(512,256,'side',r*sg,sg,s) for s in range(8)]
        D=np.concatenate([q[4] for q in R]); sh=np.concatenate([q[3] for q in R]); d=D[D>0]
        b=[d[np.random.default_rng(k).integers(0,len(d),len(d))].mean() for k in range(100)]
        out['scan'].append([sg,r,d.mean(),float(np.std(b)),float(np.mean(sh>.95))])
    print(sg,[(x[1],round(x[2],2),round(x[4],2)) for x in out['scan'] if x[0]==sg],flush=True)
for rule in ('side','grid','cell'):
    for r in (0,.33,.5,.6):
        R=[sample(512,1024,rule,r*.3,.3,s+50) for s in range(12)]
        S=np.concatenate([q[0][q[4]>0] for q in R]); out['dist'][f'{rule}_{r}']=dict(S=S.tolist(),a=np.concatenate([q[2] for q in R]).tolist())
json.dump(out,open('results/bark_T0.json','w'))
