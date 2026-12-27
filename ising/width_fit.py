import numpy as np, glob, re, json
def load(d,ps):
    G={}
    for f in sorted(glob.glob(f'results/width_d{d}_L*_{ps}.npy')+glob.glob(f'results/width_d{d}_L*_{ps}_s*.npy')): G.setdefault(int(re.search(r'_L(\d+)_',f)[1]),[]).append(np.load(f))
    return np.array(sorted(G)),[np.concatenate(G[k]) for k in sorted(G)]
if __name__=='__main__':
  o={}
  for d in (2,3):
      for ps in ((1.0,1.5,2.0) if d==2 else (.5,.7,1.0,1.5)):
          L,D=load(d,ps)
          if len(L)<3: continue
          for j,nm in ((0,'envelope'),(1,'mass')):
              w=lambda D,rng=None: np.array([np.sqrt(np.nanmean((q if rng is None else q[rng.integers(0,len(q),len(q))])[:,1:3,j]**2)) for q in D])
              z=lambda y: np.r_[np.polyfit(np.log(L),np.log(y),1)[0],np.diff(np.log(y))/np.diff(np.log(L))]
              B=np.array([z(w(D,np.random.default_rng(i))) for i in range(300)]).std(0); y=w(D); r=z(y); o[f'{d}_{ps}_{nm}']=[float(r[0]),float(B[0])]
              t=[np.sqrt(np.nanmean(q[:,:,j]**2,0)).round(1).tolist() for q in D[-1:]]
              print(d,ps,nm,'zeta %.2f(%.2f)'%(r[0],B[0]),'pairs',' '.join('%.2f(%.2f)'%x for x in zip(r[1:],B[1:])),'L',L.tolist(),'n',[len(q) for q in D],'w',y.round(1).tolist(),'by window',t)
  json.dump(o,open('results/width.json','w'))
