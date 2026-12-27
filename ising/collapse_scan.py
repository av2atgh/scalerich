from collapse import *
import json
o={}
for tag in ('side_1.0_2048','side_1.5_2048','side_2.0_2048','side_2.5_2048','side_3.0_2048','cell_1.0_2048','cell_2.0_2048','sr_1.0_2048','sr_2.0_2048','angle_1.0_2048','angle_2.0_2048'):
    z=np.load(f'results/col_{tag}.npz'); ns=int(z['ns']); v=[]
    for smin,ks in ((3,K),(10,K),(3,K[:4]),(10,K[:4]),(3,K[1:])): r=best(curves(z,range(ns),smin,ks)); v.append([*r.x,r.fun])
    B=np.array([best(curves(z,np.random.default_rng(b).integers(0,ns,ns),3,K)).x for b in range(20)]).std(0); v=np.array(v)
    m=v[:,:2].mean(0); e=np.sqrt(B**2+(np.ptp(v[:,:2],0)/2)**2); o[tag]=[*m,*e]
    print(f'{tag}: tau={m[0]:.2f}({e[0]:.2f}) Delta={m[1]:.2f}({e[1]:.2f}) costs {v[:,2].round(2)}  2-2/(3Delta)={2-2/3/m[1]:.2f}',flush=True)
json.dump({k:list(map(float,v)) for k,v in o.items()},open('results/collapse.json','w'))
