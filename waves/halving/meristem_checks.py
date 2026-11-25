import json,numpy as np,io,contextlib
src=open('meristem_sigma.py').read()
with contextlib.redirect_stdout(io.StringIO()): exec(src)
print('--- sensitivity (rms |f-1/2|, volume / area)')
def s(lab,R): print('  %-48s n=%4d  vol %.4f  area %.4f  vol MAD %.4f'%(lab,len(R),rms([r['fv'] for r in R]),rms([r['fa'] for r in R]),mad([r['fv'] for r in R])))
s('no filter',D); s('slope<.7 only',[r for r in D if r['slope']<.7]); s('volume filter only',[r for r in D if -.25<r['gv']<.45]); s('both (used)',ok); s('slope<.4 and both',[r for r in ok if r['slope']<.4]); s('tight volume |gv-.076|<.1, slope<.7',[r for r in ok if abs(r['gv']-.076)<.1]); s('seen unchanged 4 h later',[r for r in ok if 'fv2' in r]); s('first half of film',[r for r in ok if r['t']<36]); s('second half',[r for r in ok if r['t']>=36])
R=[r for r in D if r['slope']>=.7 and -.25<r['gv']<.45]; s('steep region, volume filter',R)
print('  symmetric law? mean signed f irrelevant (daughter order): frac f<.4 or >.6: %.2f'%np.mean(abs(np.array([r['fv'] for r in ok])-.5)>.1))
# exact leading roots from the empirical law, noise-corrected by shrinking to repeatable part
L2=np.log(2);W=2*np.pi/L2
def root(f,k=1):
    u=np.concatenate([f,1-f]);lu=np.log(u);z=complex(max(-3,1-8*np.pi**2*np.mean((u-.5)**2)/L2**3),W*k)
    for _ in range(200):
        e=np.exp(z*lu);F=2*np.mean(e)-1;d=2*np.mean(e*lu);st=F/d;st*=min(1,.3/abs(st));z-=st
    return z if abs(F)<1e-8 else None
for lab,k,rp in (('volume','fv',.1071),('area','fa',.0951)):
    f=np.array([r[k] for r in ok]);f=.5+(f-.5)*rp/rms(f); sg=rms(f)
    print(lab,'sigma %.3f'%sg,'leading root',root(f),'formula Re %.2f'%(1-8*np.pi**2*sg**2/L2**3),' H (entropy) %.3f vs ln2 %.3f'%(-2*np.mean(f*np.log(f)+(1-f)*np.log(1-f))/2*1,L2))
    for hk in (2,3): print('    harmonic',hk,root(f,hk))
z=root(.5+(np.array([r['fa'] for r in ok])-.5)*.0951/rms([r['fa'] for r in ok])); 
print('side waves from area law: d=2 Re=%.2f, (needs >0.5); from volume law d=3 Re=%.2f'%((z.real+1)/2,(root(.5+(np.array([r['fv'] for r in ok])-.5)*.1071/rms([r['fv'] for r in ok])).real+2)/3))
# growth noise: complete cycles (birth observed, next division observed)
rate={}
for (p,a,m,n,gvv,gaa,sl) in CELL:
    if -.25<gvv<.45 and sl<.7: rate.setdefault((p,a),[]).append(gvv)
rate={k:np.mean(v) for k,v in rate.items()}
import collections
G=[];T=[];SZ=[];sis=collections.defaultdict(list)
for p in ('plant1','plant2','plant4','plant13','plant15','plant18'):
    F={int(t):{int(i):c for i,c in v.items()} for t,v in json.load(open(f'results/willis_{p}.json')).items()};ts=sorted(F);trk={}
    for a,b in zip(ts[:-1],ts[1:]):
        if b-a==4:
            K=track(p,a,b)
            if K: trk[a]=K
    for r in [q for q in ok if q['p']==p]:
        for dd in trk[r['t']][r['m']]:
            c=dd;t=r['t']+4;exp=0.;good=True;v0=F[t][c][0]
            while t in trk and len(trk[t].get(c,[]))==1 and trk[t][c][0] in F[t+4]:
                exp+=rate.get((p,t),np.nan);c=trk[t][c][0];t+=4
            if t in trk and len(trk[t].get(c,[]))==2 and t>r['t']+8:
                G.append(np.log(F[t][c][0]/v0)-exp);T.append(t-r['t']-2+0.);SZ.append((np.log(v0),np.log(F[t][c][0]),p)); sis[(p,r['t'],r['m'])].append(t-r['t'])
G=np.array(G);T=np.array(T);ok2=np.isfinite(G)
print('complete cycles',ok2.sum(),' duration mean %.1f h, CV %.2f'%(T[ok2].mean(),T[ok2].std()/T[ok2].mean()),'(films of 76-84 h: long cycles censored)')
print('growth noise over a cycle: sd(ln growth - tissue mean) gamma = %.3f ; as equivalent split noise gamma/2 = %.3f'%(G[ok2].std(),G[ok2].std()/2))
b=np.array([q[0] for q in SZ]);dv=np.array([q[1] for q in SZ]);pp=np.array([q[2] for q in SZ])
for p in set(pp): b[pp==p]-=b[pp==p].mean();dv[pp==p]-=dv[pp==p].mean()
print('size control: slope of ln V_division on ln V_birth = %.2f (0 sizer, 1 timer, ~.5 adder), n=%d'%(np.polyfit(b,dv,1)[0],len(b)),' sd ln V_div %.3f'%dv.std())
S=np.array([v for v in sis.values() if len(v)==2]);print('sister pairs with both cycles seen:',len(S),' sd of difference in duration/sqrt2 = %.1f h; correlation %.2f'%((S[:,0]-S[:,1]).std()/2**.5,np.corrcoef(S.T)[0,1]))
se=np.sqrt(.1071**2+G[ok2].var()/4);print('combined effective noise sqrt(sigma^2+gamma^2/4) = %.3f'%se)
