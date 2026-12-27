"""Hysteresis of the partitioned Ising magnet on a D-Wave annealer: do reversed regions end on the walls?
Protocol of Pelofske et al., Sci. Adv. 12, eaeb5192 (2026). One problem = one layout at one stopping field H = g*h0 (units of J).
Offline (default): the same problems go to OfflineSampler, a classical stand-in that sees only what the chip would see.
Online: python annealer.py --submit SOLVER_NAME prints the estimated chip time and stops; add --yes to spend it.
Needs dwave-system and python-sat. Disorder: h_i = -h0(1+e_i), so it scales with the drive (one gain multiplies all local fields)."""
import argparse, json, os, warnings, numpy as np, numba as nb
warnings.filterwarnings('ignore', category=DeprecationWarning)
from model import partition

# ---------- lattice problem ----------
def bonds(L):
    return [((x,y),(x,y+1)) for x in range(L) for y in range(L-1)]+[((x,y),(x+1,y)) for x in range(L-1) for y in range(L)]
def layout(L,N,kind,seed):
    """weak-bond flags in the order of bonds(L); 'scatter' permutes those of the partition"""
    lab=partition(L,N,'side',seed,wmin=2); w=np.array([lab[a]!=lab[b] for a,b in bonds(L)])
    return np.random.default_rng(seed+7).permutation(w) if kind=='scatter' else w
def disorder(L,p,sigma,seed):
    return np.random.default_rng(seed+10007).normal(0,sigma/(2+2*p),(L,L))
def problem(emb,L,weak,p,e,H,s,ramp=10.,h0=1.,gmax=3.,reads=200):
    """h, J and solver parameters. D-Wave energy: sum h s + sum J s s; ferromagnet J<0; positive gain drives spins up"""
    if not 0<=H/h0<=gmax: raise ValueError('field outside the gain range')
    J={(emb[a],emb[b]):-(p if w else 1.) for (a,b),w in zip(bonds(L),weak)}
    h={emb[x,y]:-h0*(1+float(e[x,y])) for x in range(L) for y in range(L)}
    t0=.6; t1=round(t0+ramp*(H/h0+gmax)/(2*gmax),2); t2=round(t1+.02,2); t3=round(t2+.5,2)   # constant sweep rate; stop at H, field off in 20 ns, freeze in .5 us
    return h,J,dict(anneal_schedule=[(0.,0.),(.5,s),(t2,s),(t3,1.)],h_gain_schedule=[(0.,-gmax),(t0,-gmax),(t1,H/h0),(t2,0.),(t3,0.)],
        num_reads=reads,auto_scale=False,answer_mode='raw')
_E={}
def _edgeset(edges):
    if _E.get('id') is not edges: _E.update(id=edges,set={frozenset(x) for x in edges})
    return _E['set']
def validate(h,J,par,prop,nodes,edges):
    """raise if the chip would refuse or rescale the problem"""
    def need(c,m):
        if not c: raise ValueError(m)
    E=_edgeset(edges); A,G=par['anneal_schedule'],par['h_gain_schedule']; lo,hi=prop['h_gain_schedule_range']
    need(set(h)<=set(nodes),'missing qubit'); need(all(frozenset(x) in E for x in J),'missing coupler')
    need(all(prop['h_range'][0]<=v<=prop['h_range'][1] for v in h.values()),'h range'); need(all(prop['j_range'][0]<=v<=prop['j_range'][1] for v in J.values()),'J range')
    need(all(lo<=g<=hi for _,g in G),'gain range'); need(A[0][0]==G[0][0]==0 and A[-1][0]==G[-1][0],'schedules must share their ends')
    for S in (A,G): need(all(b[0]>a[0] for a,b in zip(S,S[1:])),'times must increase')
    need(all(abs(b[1]-a[1])/(b[0]-a[0])<=(hi-lo)/.02*(1+1e-6) for a,b in zip(G,G[1:])),'gain slope')
    need(len(A)<=prop['max_anneal_schedule_points'] and len(G)<=prop['max_h_gain_schedule_points'],'schedule points')
    need(prop['num_reads_range'][0]<=par['num_reads']<=prop['num_reads_range'][1],'reads'); need(par['auto_scale'] is False,'rescaling must be off')

# ---------- place the square grid on the chip ----------
def embed(nodes,edges,top,shape,L):
    """site -> qubit, one qubit per site, every lattice bond a coupler. Each site may use the qubits nearest its place on the chip; SAT picks one"""
    import networkx as nx, dwave_networkx as dnx
    from pysat.solvers import Cadical153
    G=nx.Graph(); G.add_nodes_from(nodes); G.add_edges_from(edges)
    if top=='zephyr': I=dnx.zephyr_graph(*shape); c=dnx.zephyr_coordinates(*shape).linear_to_zephyr; line=lambda q:c(q)[:2]
    elif top=='pegasus': I=dnx.pegasus_graph(shape[0],fabric_only=False); c=dnx.pegasus_coordinates(shape[0]).linear_to_pegasus; line=lambda q:(c(q)[0],12*c(q)[1]+c(q)[2])
    else: raise ValueError(top)
    Q=[];P=[]
    for q in sorted(G):
        u,a=line(q); b=[line(r)[1] for r in I[q] if line(r)[0]!=u]
        if b: Q.append(q); P.append((a,np.mean(b)) if u==0 else (np.mean(b),a))
    P=np.array(P,float); lo,hi=P.min(0),P.max(0)
    for fill,nd in ((.65,24),(.6,24),(.55,24),(.6,40),(.5,24)):
        var={};dom={};byq={}
        for i in range(L):
            for j in range(L):
                d=((P-(lo+hi)/2-(hi-lo)*fill*L/32*((np.array([i,j])+.5)/L-.5))**2).sum(1); dom[i,j]=[Q[k] for k in np.argsort(d,kind='stable')[:nd]]
                for q in dom[i,j]: var[(i,j),q]=len(var)+1; byq.setdefault(q,[]).append(var[(i,j),q])
        S=Cadical153()
        for (i,j),D in dom.items():
            S.add_clause([var[(i,j),q] for q in D])
            for t in ((i+1,j),(i-1,j),(i,j+1),(i,j-1)):
                if t in dom:
                    for q in D: S.add_clause([-var[(i,j),q]]+[var[t,r] for r in dom[t] if G.has_edge(q,r)])
        for vs in list(byq.values())+[[var[t,q] for q in D] for t,D in dom.items()]:
            for a in range(len(vs)):
                for b in range(a): S.add_clause([-vs[a],-vs[b]])
        if S.solve():
            M={x for x in S.get_model() if x>0}; m={t:q for (t,q),v in var.items() if v in M}
            assert len(set(m.values()))==L*L and all(G.has_edge(m[a],m[b]) for a,b in bonds(L)); return m
    raise RuntimeError('no grid found: try another L or chip')

# ---------- offline stand-in for the chip ----------
@nb.njit(cache=True)
def _relax(s,ptr,nbr,Jv,h,g):
    ch=True
    while ch:
        ch=False
        for i in range(len(s)):
            f=-g*h[i]
            for k in range(ptr[i],ptr[i+1]): f-=Jv[k]*s[nbr[k]]
            if f*s[i]<0: s[i]=-s[i]; ch=True
@nb.njit(cache=True)
def _heat(s,ptr,nbr,Jv,h,g,kT):
    for _ in range(len(s)):
        i=np.random.randint(len(s)); f=-g*h[i]
        for k in range(ptr[i],ptr[i+1]): f-=Jv[k]*s[nbr[k]]
        s[i]=1 if np.random.random()<1/(1+np.exp(-2*f/kT)) else -1
@nb.njit(cache=True)
def _seed(x): np.random.seed(x)
class OfflineSampler:
    """Classical single-flip dynamics driven by the submitted h, J and gain schedule. kT=0: relax fully at each field; kT>0: heat bath, `sweeps` per unit gain,
    and 10 sweeps with the field off. ice: Gaussian error of every h and J, redrawn at each read. No quantum dynamics."""
    def __init__(self,nodes,edges,prop,kT=0.,ice=0.,sweeps=30,seed=0,off=True):
        self.nodelist,self.edgelist,self.properties=nodes,edges,prop; self.kT,self.ice,self.sweeps,self.off=kT,ice,sweeps,off; self.rng=np.random.default_rng(seed); _seed(seed)
    def sample_ising(self,h,J,**par):
        validate(h,J,par,self.properties,self.nodelist,self.edgelist)
        q=sorted(h); ix={a:i for i,a in enumerate(q)}; n=len(q); H=np.array([h[a] for a in q]); Js=np.array(list(J.values())); a=np.array([[ix[u],ix[v]] for u,v in J])
        src=np.r_[a[:,0],a[:,1]]; o=np.argsort(src,kind='stable'); ptr=np.r_[0,np.cumsum(np.bincount(src,minlength=n))]; nbr=np.r_[a[:,1],a[:,0]][o]
        gs=[g for _,g in par['h_gain_schedule']]; out=np.empty((par['num_reads'],n),np.int8)
        for r in range(par['num_reads']):
            if r and not self.kT and not self.ice: out[r]=out[0]; continue
            hh=H+self.ice*self.rng.normal(size=n); jj=Js+self.ice*self.rng.normal(size=len(Js)); Jv=np.r_[jj,jj][o]
            s=np.where(-gs[0]*hh>0,1.,-1.)                                                  # leaves the paramagnet aligned with the first field
            for g0,g1 in zip(gs[:-2],gs[1:-1]):
                last=g1==0 and g0==gs[-3]
                if last and not self.off: break
                if self.kT:
                    m=10 if last else int(abs(g1-g0)*self.sweeps)
                    for k in range(m): _heat(s,ptr,nbr,Jv,hh,g1 if last else g0+(g1-g0)*(k+1)/m,self.kT)
                else:
                    for g in ([g1] if last else np.linspace(g0,g1,max(2,int(abs(g1-g0)/.02)))): _relax(s,ptr,nbr,Jv,hh,g)
            out[r]=s
        return Samples(q,out)
class Samples:
    def __init__(self,variables,sample): self.variables=variables; self.record=type('R',(),{'sample':sample})()

# ---------- analysis ----------
def images(ss,emb,L):
    col={q:i for i,q in enumerate(ss.variables)}; return np.asarray(ss.record.sample)[:,[col[emb[x,y]] for x in range(L) for y in range(L)]].reshape(-1,L,L)
def weak_share(im,L,weak):
    """per image: reversed fraction m, fraction of the up/down boundary lying on weak bonds"""
    B=np.array([(a[0]*L+a[1],b[0]*L+b[1]) for a,b in bonds(L)]); f=im.reshape(len(im),-1); d=f[:,B[:,0]]!=f[:,B[:,1]]; n=d.sum(1)
    return (f>0).mean(1),np.where(n>0,(d&weak).sum(1)/np.maximum(n,1),np.nan)
def campaign(sampler,emb,a,raw=None):
    """per kind: usable fraction of images, mean weak share of each layout"""
    res={}
    for kind in ('side','scatter'):
        use=[];lay=[]
        for seed in range(a.layouts):
            w=layout(a.L,a.L**2//16,kind,seed); e=disorder(a.L,a.p,a.sigma,seed); W=[]
            for H in np.linspace(*a.fields,a.nfields):
                f=raw and f'{raw}/{kind}_{seed}_p{a.p}_sg{a.sigma}_s{a.s}_H{H:.3f}.npy'
                if f and os.path.exists(f): im=np.load(f)                                  # never pay twice
                else:
                    h,J,par=problem(emb,a.L,w,a.p,e,H,a.s,reads=a.reads); validate(h,J,par,sampler.properties,sampler.nodelist,sampler.edgelist); im=images(sampler.sample_ising(h,J,**par),emb,a.L)
                    if f: np.save(f,im)
                m,x=weak_share(im,a.L,w); ok=(m>.1)&(m<.9); use.append(ok.mean()); W+=list(x[ok])
            if W: lay.append(float(np.mean(W)))
        res[kind]=dict(usable=float(np.mean(use)),layouts=lay)
    return res
def report(name,r):
    A,B=r['side']['layouts'],r['scatter']['layouts']; f=lambda v:f'{np.mean(v):.2f} [{min(v):.2f},{max(v):.2f}] n={len(v)}' if v else 'none'
    print(f"{name}: weak share partition {f(A)}  scattered {f(B)}; usable images {r['side']['usable']:.2f} {r['scatter']['usable']:.2f}",flush=True)
def fake_chip(top='zephyr',missing=.06,seed=1):
    """ideal graph with random missing qubits and couplers, and the property values listed in D-Wave's documentation"""
    import dwave_networkx as dnx
    shape=[12,4] if top=='zephyr' else [16]; G=dnx.zephyr_graph(*shape) if top=='zephyr' else dnx.pegasus_graph(*shape); g=np.random.default_rng(seed)
    G.remove_nodes_from([q for q in sorted(G) if g.random()<missing]); G.remove_edges_from([x for x in sorted(G.edges) if g.random()<.002])
    return sorted(G),[tuple(x) for x in G.edges],dict(topology=dict(type=top,shape=shape),h_range=[-4.,4.],j_range=[-1.,1.],h_gain_schedule_range=[-3.,3.],max_anneal_schedule_points=12,max_h_gain_schedule_points=20,num_reads_range=[1,10000])

if __name__=='__main__':
    P=argparse.ArgumentParser(); add=P.add_argument
    add('--L',type=int,default=32);add('--p',type=float,default=.1);add('--sigma',type=float,default=.3);add('--s',type=float,default=.5);add('--layouts',type=int,default=10)
    add('--fields',type=float,nargs=2,default=(1.,2.1));add('--nfields',type=int,default=23);add('--reads',type=int,default=None);add('--kT',type=float,default=0.);add('--ice',type=float,default=0.);add('--sweeps',type=int,default=30);add('--submit',metavar='SOLVER');add('--yes',action='store_true')
    a=P.parse_args(); a.reads=a.reads or (200 if a.submit else 5)
    if a.submit:
        from dwave.system import DWaveSampler
        c=DWaveSampler(solver=a.submit); pr=c.properties; emb=embed(c.nodelist,c.edgelist,pr['topology']['type'],pr['topology']['shape'],a.L)
        n=2*a.layouts*a.nfields; par=problem(emb,a.L,layout(a.L,a.L**2//16,'side',0),a.p,disorder(a.L,a.p,a.sigma,0),a.fields[1],a.s,reads=a.reads)[2]
        print(f'{n} problems, {n*a.reads} reads, at most {n*c.solver.estimate_qpu_access_time(a.L**2,**par)/1e6:.0f} s of chip time')
        if not a.yes: raise SystemExit('nothing submitted; add --yes to run')
        raw=f'results/annealer_raw_{a.submit}'; os.makedirs(raw,exist_ok=True)
        ef=f'{raw}/embedding.json'                                                          # images are stored in lattice order, the map is kept for the record
        json.dump([[*k,int(v)] for k,v in emb.items()],open(ef,'w')); r=campaign(c,emb,a,raw); report(a.submit,r); json.dump(dict(args=vars(a),res=r),open(f'results/annealer_{a.submit}.json','w'))
    else:
        nodes,edges,prop=fake_chip(); emb=embed(nodes,edges,'zephyr',prop['topology']['shape'],a.L)
        r=campaign(OfflineSampler(nodes,edges,prop,kT=a.kT,ice=a.ice,sweeps=a.sweeps),emb,a); report(f'offline p={a.p} kT={a.kT} control error={a.ice} sweeps={a.sweeps}',r)
        json.dump(dict(args=vars(a),res=r),open(f'results/annealer_offline_p{a.p}_kT{a.kT}_ice{a.ice}_sw{a.sweeps}.json','w'))
