"""Hysteresis of the partitioned Ising magnet on a D-Wave annealer: do reversed regions end on the walls?
Protocol of Pelofske et al., Sci. Adv. 12, eaeb5192 (2026). One problem = one layout at one stopping field H = g*h0 (units of J).
Offline (default): the same problems go to OfflineSampler, a classical stand-in that sees only what the chip would see.
Online: python annealer.py --submit SOLVER_NAME prints the estimated chip time and stops; add --yes to spend it.
Needs dwave-system and python-sat. Controls: scattered weak bonds; uniform lattice (chip's own pinning, scored on the walls the layout would have); each layout at several places on the chip;
flux offsets calibrated at zero field; statistics with and without the outer rows. Disorder: h_i = -h0(1+e_i), so it scales with the drive (one gain multiplies all local fields)."""
import argparse, json, os, warnings, numpy as np, numba as nb
warnings.filterwarnings('ignore', category=DeprecationWarning)
from model import partition

# ---------- lattice problem ----------
def bonds(L):
    return [((x,y),(x,y+1)) for x in range(L) for y in range(L-1)]+[((x,y),(x+1,y)) for x in range(L-1) for y in range(L)]
def layout(L,N,kind,seed):
    """weak-bond flags in the order of bonds(L); 'scatter' permutes those of the partition"""
    if kind=='uniform': return np.zeros(len(bonds(L)),bool)
    lab=partition(L,N,'side',seed,wmin=2); w=np.array([lab[a]!=lab[b] for a,b in bonds(L)])
    return np.random.default_rng(seed+7).permutation(w) if kind=='scatter' else w
def disorder(L,p,sigma,seed):
    return np.random.default_rng(seed+10007).normal(0,sigma/(2+2*p),(L,L))
def problem(emb,L,weak,p,e,H,s,ramp=10.,gmax=3.,reads=200,Hmax=3.,flux=None):
    """h, J and solver parameters. D-Wave energy: sum h s + sum J s s; ferromagnet J<0; positive gain drives spins up"""
    if not 0<=H<=Hmax: raise ValueError('field outside the sweep')
    h0=Hmax/gmax                                                                            # sweep always starts at -Hmax
    J={(emb[a],emb[b]):-(p if w else 1.) for (a,b),w in zip(bonds(L),weak)}
    h={emb[x,y]:-h0*(1+float(e[x,y])) for x in range(L) for y in range(L)}
    t0=.6; t1=round(t0+ramp*(H/h0+gmax)/(2*gmax),2); t2=round(t1+.02,2); t3=round(t2+.5,2)   # constant sweep rate; stop at H, field off in 20 ns, freeze in .5 us
    return h,J,dict(anneal_schedule=[(0.,0.),(.5,s),(t2,s),(t3,1.)],h_gain_schedule=[(0.,-gmax),(t0,-gmax),(t1,H/h0),(t2,0.),(t3,0.)],
        num_reads=reads,auto_scale=False,answer_mode='raw',**({} if flux is None else dict(flux_biases=list(flux),flux_drift_compensation=False)))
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
    need('flux_biases' not in par or len(par['flux_biases'])==prop['num_qubits'],'flux biases: one per qubit')
    need(prop['num_reads_range'][0]<=par['num_reads']<=prop['num_reads_range'][1],'reads'); need(par['auto_scale'] is False,'rescaling must be off')

# ---------- place the square grid on the chip ----------
def embed(nodes,edges,top,shape,L,shift=(0,0)):
    """site -> qubit, one qubit per site, every lattice bond a coupler. Each site may use the qubits nearest its place on the chip; SAT picks one.
    shift: displacement of the grid on the chip, as a fraction of the chip"""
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
                d=((P-(lo+hi)/2-(hi-lo)*(np.array(shift)+fill*L/32*((np.array([i,j])+.5)/L-.5)))**2).sum(1); dom[i,j]=[Q[k] for k in np.argsort(d,kind='stable')[:nd]]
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

def turn(emb,L,k):
    """the same qubits with the lattice turned by k quarter turns (k>=4: also reflected)"""
    def g(x,y):
        if k>=4: x,y=y,x
        for _ in range(k%4): x,y=y,L-1-x
        return x,y
    return {(x,y):emb[g(x,y)] for x,y in emb}
def places(nodes,edges,top,shape,L,n):
    """n placements: displaced where the chip allows it, and turned"""
    out=[]
    for i in range(n):
        for d in (.12,.08,.04,0.):
            try: m=embed(nodes,edges,top,shape,L,shift=(d*(1,-1,1,-1)[i%4],d*(1,-1,-1,1)[i%4])); break
            except RuntimeError:
                if d==0: raise
        out.append(turn(m,L,(0,2,5,7)[i%4]))
    return out

# ---------- calibration at zero field ----------
def calibrate(sampler,emb,s,reads=500,steps=8,probe=2e-5,damp=.7):
    """flux offsets that bring every uncoupled qubit to zero mean at zero field. Size and sign of the response are measured with a uniform probe.
    Couplings are off: a coupled ferromagnet orders as a whole and hides single-qubit biases. Offsets that couplers induce are therefore not removed."""
    q=sorted(emb.values()); fb=np.zeros(sampler.properties['num_qubits']); track=[]
    def mean(fb):
        t=[0.,.6,10.6,10.62,11.12]; par=dict(anneal_schedule=[(0.,0.),(.5,s),(10.62,s),(11.12,1.)],h_gain_schedule=[(x,0.) for x in t],num_reads=reads,auto_scale=False,answer_mode='raw',flux_biases=list(fb),flux_drift_compensation=False)
        h={a:0. for a in q}; validate(h,{},par,sampler.properties,sampler.nodelist,sampler.edgelist); ss=sampler.sample_ising(h,{},**par); c={a:i for i,a in enumerate(ss.variables)}
        return np.asarray(ss.record.sample)[:,[c[a] for a in q]].mean(0)
    x=lambda m:np.arctanh(np.clip(m,-1+1/reads,1-1/reads)); u=np.zeros_like(fb); u[q]=probe; m0=mean(fb-u); m1=mean(fb+u); slope=np.median(x(m1)-x(m0))/(2*probe)
    if abs(np.mean(m1-m0))<4*(2/reads/len(q))**.5: raise RuntimeError('no response to the flux probe: raise probe or reads')
    for _ in range(steps):
        m=mean(fb); track.append(float(m.std())); fb[q]-=damp*x(m)/slope
    track.append(float(mean(fb).std())); return fb,track

# ---------- offline stand-in for the chip ----------
@nb.njit(cache=True)
def _relax(s,ptr,nbr,Jv,h,g,b):
    ch=True
    while ch:
        ch=False
        for i in range(len(s)):
            f=b[i]-g*h[i]
            for k in range(ptr[i],ptr[i+1]): f-=Jv[k]*s[nbr[k]]
            if f*s[i]<0: s[i]=-s[i]; ch=True
@nb.njit(cache=True)
def _heat(s,ptr,nbr,Jv,h,g,b,kT):
    for _ in range(len(s)):
        i=np.random.randint(len(s)); f=b[i]-g*h[i]
        for k in range(ptr[i],ptr[i+1]): f-=Jv[k]*s[nbr[k]]
        s[i]=1 if np.random.random()<1/(1+np.exp(-2*f/kT)) else -1
@nb.njit(cache=True)
def _seed(x): np.random.seed(x)
class OfflineSampler:
    """Classical single-flip dynamics driven by the submitted h, J and gain schedule. kT=0: relax fully at each field; kT>0: heat bath, `sweeps` per unit gain,
    and 10 sweeps with the field off. ice: Gaussian error of every h and J, redrawn at each read.
    bias, cerr: fixed imperfections of this chip, a static field on each qubit and an error of each coupler; flux: field per unit flux offset (hidden from the script). No quantum dynamics."""
    def __init__(self,nodes,edges,prop,kT=0.,ice=0.,sweeps=30,seed=0,off=True,bias=0.,cerr=0.,flux=1.5e4):
        self.nodelist,self.edgelist,self.properties=nodes,edges,prop; self.kT,self.ice,self.sweeps,self.off=kT,ice,sweeps,off; self.rng=np.random.default_rng(seed); _seed(seed)
        g=np.random.default_rng(99); self.b=bias*g.normal(size=max(nodes)+1); self.c={frozenset(x):cerr*v for x,v in zip(edges,g.normal(size=len(edges)))} if cerr else {}; self.flux=flux
    def sample_ising(self,h,J,**par):
        validate(h,J,par,self.properties,self.nodelist,self.edgelist)
        q=sorted(h); ix={a:i for i,a in enumerate(q)}; n=len(q); H=np.array([h[a] for a in q]); Js=np.array([v+self.c.get(frozenset(k),0.) for k,v in J.items()]); a=np.array([[ix[u],ix[v]] for u,v in J],int).reshape(-1,2)
        b=self.b[q]+self.flux*np.array(par.get('flux_biases',np.zeros(len(self.b))))[q]
        src=np.r_[a[:,0],a[:,1]]; o=np.argsort(src,kind='stable'); ptr=np.r_[0,np.cumsum(np.bincount(src,minlength=n))]; nbr=np.r_[a[:,1],a[:,0]][o]
        gs=[g for _,g in par['h_gain_schedule']]; out=np.empty((par['num_reads'],n),np.int8)
        for r in range(par['num_reads']):
            if r and not self.kT and not self.ice: out[r]=out[0]; continue
            hh=H+self.ice*self.rng.normal(size=n); jj=Js+self.ice*self.rng.normal(size=len(Js)); Jv=np.r_[jj,jj][o]
            s=np.where(-gs[0]*hh>0,1.,-1.) if gs[0] else self.rng.choice([-1.,1.],n)                                             # leaves the paramagnet aligned with the first field
            for g0,g1 in zip(gs[:-2],gs[1:-1]):
                last=g1==0 and g0==gs[-3]
                if last and not self.off: break
                if self.kT:
                    m=10 if last else int(abs(g1-g0)*self.sweeps)
                    for k in range(m): _heat(s,ptr,nbr,Jv,hh,g1 if last else g0+(g1-g0)*(k+1)/m,b,self.kT)
                else:
                    for g in ([g1] if last else np.linspace(g0,g1,max(2,int(abs(g1-g0)/.02)))): _relax(s,ptr,nbr,Jv,hh,g,b)
            out[r]=s
        return Samples(q,out)
class Samples:
    def __init__(self,variables,sample): self.variables=variables; self.record=type('R',(),{'sample':sample})()

# ---------- analysis ----------
def images(ss,emb,L):
    col={q:i for i,q in enumerate(ss.variables)}; return np.asarray(ss.record.sample)[:,[col[emb[x,y]] for x in range(L) for y in range(L)]].reshape(-1,L,L)
def weak_share(im,L,weak,edge=0):
    """per image, leaving out `edge` outer rows: reversed fraction m, fraction of the up/down boundary lying on the bonds flagged weak"""
    B=bonds(L); inn=np.array([all(edge<=c<L-edge for z in b for c in z) for b in B]); I=np.array([(a[0]*L+a[1],b[0]*L+b[1]) for a,b in B])[inn]; k=np.asarray(weak)[inn]
    f=im.reshape(len(im),-1); d=f[:,I[:,0]]!=f[:,I[:,1]]; n=d.sum(1); m=(im[:,edge:L-edge,edge:L-edge]>0).mean((1,2)); return m,np.where(n>0,(d&k).sum(1)/np.maximum(n,1),np.nan)
KINDS=('side','scatter','uniform')
def campaign(sampler,embs,a,flux=None,raw=None):
    """per kind and edge cut: usable fraction of images, weak share of each layout at each place. 'uniform' is scored on the walls of the partition"""
    res={}; gmax=min(3.,sampler.properties['h_gain_schedule_range'][1])
    for kind in KINDS:
        use={c:[] for c in a.edge}; lay={c:[] for c in a.edge}; lo,hi=a.ufields if kind=='uniform' else a.fields
        for seed in range(a.layouts):
            w=layout(a.L,a.L**2//16,kind,seed); mask=layout(a.L,a.L**2//16,'side',seed) if kind=='uniform' else w; e=disorder(a.L,a.p,a.sigma,seed); row={c:[] for c in a.edge}
            for i,emb in enumerate(embs):
                W={c:[] for c in a.edge}
                for H in np.linspace(lo,hi,a.nfields):
                    fn=raw and f'{raw}/{kind}_{seed}_at{i}_p{a.p}_sg{a.sigma}_s{a.s}_H{H:.3f}_r{a.reads}{"_cal" if flux else ""}.npy'
                    if fn and os.path.exists(fn): im=np.load(fn)                            # never pay twice
                    else:
                        h,J,par=problem(emb,a.L,w,a.p,e,H,a.s,gmax=gmax,reads=a.reads,flux=flux and flux[i]); validate(h,J,par,sampler.properties,sampler.nodelist,sampler.edgelist)
                        im=images(sampler.sample_ising(h,J,**par),emb,a.L)
                        if fn: np.save(fn,im)
                    for c in a.edge: m,x=weak_share(im,a.L,mask,c); ok=(m>.1)&(m<.9)&(x==x); use[c].append(ok.mean()); W[c]+=list(x[ok])
                for c in a.edge: row[c].append(float(np.mean(W[c])) if W[c] else None)
            for c in a.edge: lay[c].append(row[c])
        res[kind]={str(c):dict(usable=float(np.mean(use[c])),layouts=lay[c],wall_density=None if kind!='uniform' else float(np.mean([layout(a.L,a.L**2//16,'side',q).mean() for q in range(a.layouts)]))) for c in a.edge}
    return res
def report(name,res):
    """mean over layouts [range]; dplace: rms difference of one layout between places on the chip"""
    print(name)
    for c in res['side']:
        for kind in KINDS:
            x=res[kind][c]; v=[np.mean([y for y in l if y is not None]) for l in x['layouts'] if any(y is not None for y in l)]; d=[np.std(l) for l in x['layouts'] if len(l)>1 and None not in l]
            print(f"  edge cut {c} {kind:8s}",f"{np.mean(v):.2f} [{min(v):.2f},{max(v):.2f}] n={len(v)} dplace {np.sqrt(np.mean(np.square(d))) if d else np.nan:.3f}" if v else 'none',f"usable {x['usable']:.2f}",f"(chance {x['wall_density']:.2f})" if x['wall_density'] else '',flush=True)
def fake_chip(top='zephyr',missing=.06,seed=1):
    """ideal graph with random missing qubits and couplers, and the property values listed in D-Wave's documentation"""
    import dwave_networkx as dnx
    shape=[12,4] if top=='zephyr' else [16]; G=dnx.zephyr_graph(*shape) if top=='zephyr' else dnx.pegasus_graph(*shape); g=np.random.default_rng(seed)
    G.remove_nodes_from([q for q in sorted(G) if g.random()<missing]); G.remove_edges_from([x for x in sorted(G.edges) if g.random()<.002])
    return sorted(G),[tuple(x) for x in G.edges],dict(topology=dict(type=top,shape=shape),h_range=[-4.,4.],j_range=[-1.,1.],h_gain_schedule_range=[-3.,3.],max_anneal_schedule_points=12,max_h_gain_schedule_points=20,num_reads_range=[1,10000],num_qubits=max(G)+1)

if __name__=='__main__':
    P=argparse.ArgumentParser(); add=P.add_argument
    add('--L',type=int,default=32);add('--p',type=float,default=.1);add('--sigma',type=float,default=.3);add('--s',type=float,default=.7);add('--layouts',type=int,default=10)
    add('--fields',type=float,nargs=2,default=(1.,2.1));add('--nfields',type=int,default=23);add('--ufields',type=float,nargs=2,default=(1.3,2.4));add('--places',type=int,default=2);add('--edge',type=int,nargs='+',default=[0,2]);add('--no-cal',action='store_true');add('--reads',type=int,default=None);add('--bias',type=float,default=0.);add('--cerr',type=float,default=0.);add('--kT',type=float,default=0.);add('--ice',type=float,default=0.);add('--sweeps',type=int,default=30);add('--submit',metavar='SOLVER');add('--yes',action='store_true')
    a=P.parse_args(); a.reads=a.reads or (100 if a.submit else 2)
    if a.submit:
        from dwave.system import DWaveSampler
        c=DWaveSampler(solver=a.submit); pr=c.properties; embs=places(c.nodelist,c.edgelist,pr['topology']['type'],pr['topology']['shape'],a.L,a.places)
        n=len(KINDS)*a.layouts*a.places*a.nfields; par=problem(embs[0],a.L,layout(a.L,a.L**2//16,'side',0),a.p,disorder(a.L,a.p,a.sigma,0),2.4,a.s,gmax=min(3.,pr['h_gain_schedule_range'][1]),reads=a.reads)[2]
        cal=0 if a.no_cal else 11*a.places; t=c.solver.estimate_qpu_access_time; print(f"{n} problems of {a.reads} reads and {cal} calibration problems of 500; at most {(n*t(a.L**2,**par)+cal*t(a.L**2,**{**par,'num_reads':500}))/1e6:.0f} s of chip time")
        if not a.yes: raise SystemExit('nothing submitted; add --yes to run')
        raw=f'results/annealer_raw_{a.submit}'; os.makedirs(raw,exist_ok=True); flux=None; ef=f'{raw}/places{a.places}_s{a.s}.json'
        if os.path.exists(ef):                                                              # resume with the same qubits and offsets
            old=json.load(open(ef)); embs=[{(x,y):q for x,y,q in m} for m in old['embs']]; flux=old['flux'] and [np.array(v) for v in old['flux']]
        else:
            if not a.no_cal:
                flux=[]
                for m in embs: fb,tr=calibrate(c,m,a.s); flux.append(fb); print('calibration, spread of qubit means:',np.round(tr,3))
            json.dump(dict(embs=[[[*k,int(v)] for k,v in m.items()] for m in embs],flux=flux and [list(map(float,v)) for v in flux]),open(ef,'w'))
        r=campaign(c,embs,a,flux,raw); report(a.submit,r); json.dump(dict(args=vars(a),res=r),open(f'results/annealer_{a.submit}_s{a.s}_p{a.p}.json','w'))
    else:
        nodes,edges,prop=fake_chip(); embs=places(nodes,edges,'zephyr',prop['topology']['shape'],a.L,a.places); S=OfflineSampler(nodes,edges,prop,kT=a.kT,ice=a.ice,sweeps=a.sweeps,bias=a.bias,cerr=a.cerr); flux=None
        if not a.no_cal and a.kT:
            flux=[]
            for m in embs: fb,tr=calibrate(S,m,a.s); flux.append(fb); print('calibration, spread of qubit means:',np.round(tr,3))
        r=campaign(S,embs,a,flux); tag=f'p{a.p}_kT{a.kT}_ice{a.ice}_sw{a.sweeps}_b{a.bias}_c{a.cerr}_{"cal" if flux else "raw"}'; report('offline '+tag,r)
        json.dump(dict(args=vars(a),res=r),open(f'results/annealer_offline_{tag}.json','w'))
