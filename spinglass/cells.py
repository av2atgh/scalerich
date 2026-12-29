"""Cells of a recursive partition as Ising moments with antiferromagnetic walls (rigid cells, T<T1).
E = sum over walls of w s_i s_j, w = wall length (units |p| J m1^2). Junctions with an odd number of walls are frustrated: an odd number of their walls is unsatisfied.
Ground state = minimum total length of unsatisfied walls with that parity at every junction (minimum-weight matching), exact for a planar system.
Geometry: box R x R (mean cell area 1), left and right sides glued along one extra wall, open top and bottom."""
import numpy as np, pymatching
def partition(R,seed,rule='side'):
    """leaves (x0,x1,y0,y1); cuts at rate = area; 'side': cut across a side with probability proportional to it; 'random': axis at random"""
    if rule[:4]=='cell' or rule[:6]=='frozen': return partition2(R,seed,rule)
    g=np.random.default_rng(seed); st=[(0.,float(R),0.,float(R),1.)]; out=[]
    while st:
        x0,x1,y0,y1,t=st.pop(); w,h=x1-x0,y1-y0; t-=g.exponential(1/(w*h))
        if t<0: out.append((x0,x1,y0,y1)); continue
        u=g.random()
        if g.random()<(w/(w+h) if rule=='side' else .5): c=x0+u*w; st+=[(x0,c,y0,y1,t),(c,x1,y0,y1,t)]
        else: c=y0+u*h; st+=[(x0,x1,y0,c,t),(x0,x1,c,y1,t)]
    return np.array(out)
def partition2(R,seed,rule):
    """'cell': next cell to cut picked at random whatever its area, R^2 cells (broad areas); 'cellrandom': same, axis at random;
    'frozen<q>': as 'side', but each daughter is frozen (never cut again) with probability q: areas ~ a^-(2-2q) above the live scale 1"""
    g=np.random.default_rng(seed); st=[(0.,float(R),0.,float(R))]
    def cut(c,axr):
        x0,x1,y0,y1=c; w,h=x1-x0,y1-y0; u=g.random()
        if g.random()<(.5 if axr else w/(w+h)): z=x0+u*w; return (x0,z,y0,y1),(z,x1,y0,y1)
        z=y0+u*h; return (x0,x1,y0,z),(x0,x1,z,y1)
    if rule[:4]=='cell':
        while len(st)<R*R: i=g.integers(len(st)); st[i],b=cut(st[i],rule=='cellrandom'); st.append(b)
        return np.array(st)
    q=float(rule[6:]); st=[(st[0],1.)]; out=[]
    while st:
        c,t=st.pop(); t-=g.exponential(1/((c[1]-c[0])*(c[3]-c[2])))
        if t<0: out.append(c); continue
        for d in cut(c,False): (out.append(d) if g.random()<q else st.append((d,t)))
    return np.array(out)
def walls(box,R):
    """wall segments between two cells: (i, j, length, end a, end b); ends are junction coordinates, x=R identified with x=0"""
    out=[]
    for ax in (0,1):
        lo,hi,a,b=(0,1,2,3) if ax==0 else (2,3,0,1); L={};H={}
        for i,c in enumerate(box):
            if ax==0 or c[hi]<R: L.setdefault(c[hi]%R if ax==0 else c[hi],[]).append(i)
            if ax==0 or c[lo]>0: H.setdefault(c[lo],[]).append(i)
        for x in L:
            p=sorted(L[x],key=lambda i:box[i,a]); q=sorted(H[x],key=lambda i:box[i,a]); i=j=0
            while i<len(p) and j<len(q):
                s=max(box[p[i],a],box[q[j],a]); e=min(box[p[i],b],box[q[j],b])
                if e>s: out.append((p[i],q[j],e-s,(x,s) if ax==0 else (s%R,x),(x,e) if ax==0 else (e%R,x)))
                if box[p[i],b]<box[q[j],b]: i+=1
                elif box[p[i],b]>box[q[j],b]: j+=1
                else: i+=1;j+=1
    return out
class System:
    def __init__(s,R,seed,rule='side',sign='af'):
        """sign 'af': all walls antiferromagnetic; 'random': each wall +- with probability 1/2 (spin-glass control on the same cells); 'ferro': all ferromagnetic"""
        s.R=R; s.box=partition(R,seed,rule); W=walls(s.box,R); s.n=len(s.box); s.i=np.array([w[0] for w in W]); s.j=np.array([w[1] for w in W]); s.w=np.array([w[2] for w in W])
        s.seam=np.array([w[3][0]==0==w[4][0] and w[3][1]!=w[4][1] for w in W])
        g=np.random.default_rng(seed+10**6); s.sg=np.ones(len(W),int) if sign=='af' else -np.ones(len(W),int) if sign=='ferro' else g.choice([-1,1],len(W))
        ix={'bot':0,'top':1}; k=lambda p:0 if p[1]==0 else 1 if p[1]==R else ix.setdefault(p,len(ix)); s.a=np.array([k(w[3]) for w in W]); s.b=np.array([k(w[4]) for w in W]); s.m=len(ix)
        s.par=np.bincount(np.r_[s.a,s.b],weights=np.r_[s.sg,s.sg]==1,minlength=s.m).astype(int)%2; s.deg=np.bincount(np.r_[s.a,s.b],minlength=s.m)
        best={}                                                                             # closed walls are never unsatisfied in a ground state; of parallel walls only the shortest can be
        for e,(a,b) in enumerate(zip(s.a,s.b)):
            if a!=b:
                k=(min(a,b),max(a,b))
                if k not in best or s.w[e]<s.w[best[k]]: best[k]=e
        M=pymatching.Matching()
        for (a,b),e in best.items(): M.add_edge(int(a),int(b),weight=float(s.w[e]),fault_ids={e})
        s.M=M
    def ground(s,t):
        """length of unsatisfied walls and which they are, with parity t at the open top"""
        z=s.par.copy(); z[1]=t; z[0]=(z[2:].sum()+t)%2; f=np.asarray(s.M.decode(z)).astype(bool); f=np.r_[f,np.zeros(len(s.w)-len(f),bool)]; return s.w[f].sum(),f
    def two(s):
        """ground states with the two boundary conditions around the cylinder"""
        return s.ground(0),s.ground(1)
if __name__=='__main__':
    import time
    for R in (8,32,64,128):
        t=time.time(); S=System(R,1); (A,f),(B,_)=S.two(); print(R,S.n,len(S.w),'degree 3 junctions',(S.deg[2:]==3).mean().round(3),'walls/R^2',round(S.w.sum()/R**2,3),'unsat length share',round(min(A,B)/S.w.sum(),4),'dE',round(2*abs(A-B),3),round(time.time()-t,2),'s')
