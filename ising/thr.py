"""Threshold of the system-spanning jump at delta=0: p/sigma where the median-ish mean of smax/N crosses 1/2, bootstrap over samples."""
import numpy as np, glob, re, json
def load():
    D={}
    for f in glob.glob('results/nd_d*_a64_*.npz'):
        d,L,ps=re.match(r'results/nd_d(\d)_L(\d+)_a64_([\d.]+)_\d+\.npz',f).groups(); D.setdefault((int(d),int(L)),{}).setdefault(float(ps),[]).extend(np.load(f)['smax'])
    return D
def cross(x,y,v=.5):
    i=np.where((y[1:]>=v)&(y[:-1]<v))[0]
    return np.nan if not len(i) else x[i[0]]+(v-y[i[0]])*(x[i[0]+1]-x[i[0]])/(y[i[0]+1]-y[i[0]])
if __name__=='__main__':
    o={}
    for (d,L),c in sorted(load().items()):
        x=np.array(sorted(c)); g=np.random.default_rng(0); y=np.array([np.mean(c[k]) for k in x])
        B=[cross(x,np.array([np.mean(g.choice(c[k],len(c[k]))) for k in x])) for _ in range(400)]; r=[cross(x,y,v) for v in (.1,.5,.9)]
        print(d,L,'p/s at smax/N=.1,.5,.9:',np.round(r,3),'err(.5) %.3f'%np.nanstd(B),' curve',dict(zip(x.tolist(),y.round(3).tolist()))); o[f'{d}_{L}']=[*r,float(np.nanstd(B))]
    json.dump(o,open('results/thr.json','w'))
