"""Domain-size dependence of the T=0 avalanches at sigma=.3, 256 domains."""
from barkhausen import *
o={}
for l in (16,32,64):
    v=[]
    for r in (.2,.4,.5,.6):
        d=np.concatenate([(lambda D:D[D>0])(sample(16*l,256,'side',r*.3,.3,s)[4]) for s in range({16:16,32:10,64:6}[l])]); v.append((r,float(d.mean()),float(d.std()/len(d)**.5)))
    o[l]=v; print(l,[(a,round(b,2),round(c,2)) for a,b,c in v],flush=True)
json.dump(o,open('results/bark_size.json','w'))
