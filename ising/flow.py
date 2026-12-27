"""Local tau in windows of S, pooling only delta whose cutoff lies above the window (S delta^.72 < .008); joint ML with a common tau; bootstrap over samples."""
import numpy as np, glob
from scipy.optimize import minimize_scalar
a=64; K=[3e-7,1e-6,3e-6,1e-5,3e-5]; W=[(1,4),(4,16),(16,64),(64,256)]
def ml(x,lo,hi):
    if len(x)<30: return np.nan
    m=np.log(x/lo).mean(); R=np.log(hi/lo)
    n=lambda t:t*m+(np.log(R) if abs(t-1)<1e-7 else np.log((1-np.exp(-(t-1)*R))/(t-1)))
    return minimize_scalar(n,bounds=(-1,4),method='bounded').x
if __name__=='__main__':
  for t in ('side_1.0','side_1.5','side_2.0','side_2.5','side_3.0','cell_1.0','cell_2.0','sr_1.0','sr_2.0','angle_1.0','angle_2.0'):
    z=np.load(f'results/col_{t}_2048.npz'); ns=int(z['ns']); o=[]
    for lo,hi in W:
        ks=[k for k in K if hi*k**.72<.008]
        if not ks: o.append('-'); continue
        s=[np.concatenate([z[f'{k:.0e}_{i}'] for k in ks])/a for i in range(ns)]; s=[x[(x>=lo)&(x<hi)] for x in s]
        B=[ml(np.concatenate([s[i] for i in np.random.default_rng(b).integers(0,ns,ns)]),lo,hi) for b in range(60)]
        x=np.concatenate(s); o.append(f'{ml(x,lo,hi):.2f}({np.nanstd(B):.2f})n{len(x)}')
    print(t,' '.join(o),'| jumps S>=3a per delta:',[sum((z[f'{k:.0e}_{i}']>=3*a).sum() for i in range(ns)) for k in K],flush=True)
