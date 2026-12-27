"""Does the partition stay statistically the same as it is iterated at fixed mean domain area? (continuum, no lattice cutoff)
Half-perimeter per domain / sqrt(mean area) = wall length per domain in units of l.
'random': random cut axis; 'side': cut side w with prob w/(w+h); 'long': cut the longer side. Cell picked by area."""
import numpy as np
def run(T,rule,rng):
    n=2*T; w=np.ones(T); h=np.ones(T); k=1
    # area pick by random points: descend a binary tree of cuts
    ch=[None]; box=[(0.,1.,0.,1.)]
    for _ in range(T-1):
        x,y=rng.random(2); c=0
        while ch[c] is not None:
            ax,v,a,b=ch[c]; c=a if (x if ax==0 else y)<v else b
        x0,x1,y0,y1=box[c]; W=x1-x0; H=y1-y0
        ax=0 if (rng.random()<.5 if rule=='random' else rng.random()<W/(W+H) if rule=='side' else W>H) else 1
        a=len(box); ch[c]=(ax,x if ax==0 else y,a,a+1); ch+= [None,None]
        box+= [(x0,x,y0,y1),(x,x1,y0,y1)] if ax==0 else [(x0,x1,y0,y),(x0,x1,y,y1)]
    b=np.array([q for q,z in zip(box,ch) if z is None]); W=b[:,1]-b[:,0]; H=b[:,3]-b[:,2]; s=T**.5
    return ((W+H).mean()*s, np.median(np.maximum(W,H)/np.minimum(W,H)), (np.minimum(W,H)*s<.1).mean(), ((W*H)**2).mean()*T*T)
if __name__=='__main__':
    Ts=(64,256,1024,4096,16384)
    for rule in ('random','side','long'):
        R=np.array([np.mean([run(T,rule,np.random.default_rng(i)) for i in range(max(3,min(60,40000//T)))],0) for T in Ts])
        print(rule,'\n  domains          ',Ts,'\n  wall length/(l)  ',R[:,0].round(3),' log-log slope',np.polyfit(np.log(Ts[1:]),np.log(R[1:,0]),1)[0].round(3),'\n  median aspect    ',R[:,1].round(2),'\n  frac width<0.1 l ',R[:,2].round(3),'\n  <a^2>/<a>^2      ',R[:,3].round(2))
