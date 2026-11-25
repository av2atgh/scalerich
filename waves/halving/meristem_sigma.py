"""Split noise, orientation noise, size noise and growth noise of shoot meristem L1 divisions (Willis et al. 2016)."""
import json,glob,re,numpy as np
ROOT='/Users/avazquez/av2atg/scalerich/bio/data/raw/plant_willis2016/PNAS'
rng=np.random.default_rng(0)
def track(p,a,b):
    K={}
    try: f=open(f'{ROOT}/{p}/tracking_data/{a}hrs_to_{b}hrs.txt')
    except FileNotFoundError: return None
    for l in f:
        if ':' in l:
            m,d=l.split(':',1); K[int(m)]=[int(x) for x in d.replace(',',' ').split()]
    return K
def shape(*cs):
    """in-plane covariance (tangent plane) of a union of cells: returns 3D eigvals, long axis, centroid"""
    S=np.sum([c[2:9] for c in cs],axis=0); P,X,Y,Z,XX,YY,XY=S; gx=np.average([c[10] for c in cs],weights=[c[2] for c in cs]);gy=np.average([c[11] for c in cs],weights=[c[2] for c in cs])
    C=np.array([[XX/P-(X/P)**2,XY/P-X*Y/P**2],[XY/P-X*Y/P**2,YY/P-(Y/P)**2]]);J=np.array([[1,0],[0,1],[gx,gy]]);w,V=np.linalg.eigh(J@C@J.T)
    return w,V[:,2],J
D=[];CELL=[];rep=[]
for p in ('plant1','plant2','plant4','plant13','plant15','plant18'):
    F={int(t):{int(i):c for i,c in v.items()} for t,v in json.load(open(f'results/willis_{p}.json')).items()}; ts=sorted(F); trk={}
    for a,b in zip(ts[:-1],ts[1:]):
        if b-a==4:
            K=track(p,a,b)
            if K: trk[a]=K
    gr=[]
    for a,K in trk.items():
        for m,d in K.items():
            if m in F[a] and all(x in F[a+4] for x in d) and d:
                gr.append((a,m,len(d),np.log(sum(F[a+4][x][0] for x in d)/F[a][m][0]),np.log(sum(F[a+4][x][1] for x in d)/F[a][m][1]),F[a][m][9]))
    CELL+= [(p,)+g for g in gr]
    for a,K in trk.items():
        for m,d in K.items():
            if len(d)!=2 or m not in F[a]: continue
            A=F[a][m]; 
            if not all(x in F[a+4] for x in d): continue
            c1,c2=F[a+4][d[0]],F[a+4][d[1]]
            if min(c1[2],c2[2])<60: continue     # both daughters visible on the surface
            w,ax,J=shape(c1,c2); u=J@np.array([c1[3]/c1[2]-c2[3]/c2[2],c1[4]/c1[2]-c2[4]/c2[2]]); u/=np.linalg.norm(u)
            wm,axm,_=shape(A); um=np.arccos(min(1,abs(u@axm)))
            r=dict(p=p,t=a,m=m,fv=c1[0]/(c1[0]+c2[0]),fa=c1[1]/(c1[1]+c2[1]),vm=A[0],am=A[1],gv=np.log((c1[0]+c2[0])/A[0]),slope=A[9],ang=np.degrees(np.arccos(min(1,abs(u@ax)))),angm=np.degrees(um),asp=np.sqrt(wm[2]/wm[1]),asp2=np.sqrt(w[2]/w[1]))
            nx=trk.get(a+4)
            if nx and all(len(nx.get(x,[]))==1 for x in d):
                e1,e2=[F[a+8].get(nx[x][0]) for x in d]
                if e1 and e2: r['fv2']=e1[0]/(e1[0]+e2[0]); r['fa2']=e1[1]/(e1[1]+e2[1])
            D.append(r)
print('two-daughter divisions with both daughters on the surface:',len(D))
g=np.array([r['gv'] for r in D]); ok=[r for r in D if -.25<r['gv']<.45 and r['slope']<.7]; print('kept (volume conserved within mother-to-sum ratio exp(-.25..45), slope<.7):',len(ok), ' ln growth of dividing cells median %.3f'%np.median(g))
def rms(x): return np.sqrt(np.mean((np.asarray(x)-.5)**2))
def boot(x,f,n=1000): x=np.asarray(x); return np.std([f(x[rng.integers(0,len(x),len(x))]) for _ in range(n)])
mad=lambda x:1.4826*np.median(abs(np.asarray(x)-.5))
for lab,k,k2 in (('volume','fv','fv2'),('L1 area','fa','fa2')):
    x=[r[k] for r in ok]; print('%s: rms |f-1/2| = %.4f +- %.4f, robust (MAD) %.4f, |f-.5| quartiles %s'%(lab,rms(x),boot(x,rms),mad(x),np.round(np.percentile(np.abs(np.array(x)-.5),[25,50,75,95]),3)))
    for p in sorted({r['p'] for r in ok}): print('    ',p,len([1 for r in ok if r['p']==p]),'%.4f'%rms([r[k] for r in ok if r['p']==p]),end='')
    print()
    y=[(r[k],r[k2]) for r in ok if k2 in r]; y=np.array(y); d=y[:,1]-y[:,0]; c=np.mean((y[:,0]-.5)*(y[:,1]-.5)); cb=np.std([np.mean((y[i,0]-.5)*(y[i,1]-.5)) for i in (rng.integers(0,len(y),len(y)) for _ in range(1000))])
    print('    pairs seen twice (4 h apart): n=%d, sd of change %.4f (=> single-measurement noise <= %.4f); repeatable part sqrt(cov) = %.4f +- %.4f'%(len(y),d.std(),d.std()/2**.5,np.sqrt(c),cb/2/np.sqrt(c)))
L2=np.log(2); print('critical: counts .046, orientations 2D .065 (formula)')
ang=np.array([r['ang'] for r in ok]); am=np.array([r['angm'] for r in ok]);asp=np.array([r['asp'] for r in ok])
print('angle between division axis and long axis of the mother (previous frame): median %.0f deg; fraction <30: %.2f, >60: %.2f (random .33,.33)'%(np.median(am),(am<30).mean(),(am>60).mean()))
for lo,hi in ((1,1.15),(1.15,1.3),(1.3,1.5),(1.5,3)):
    s=(asp>=lo)&(asp<hi); print('   mother aspect %.2f-%.2f: n=%d, median angle %.0f, <45 deg: %.2f'%(lo,hi,s.sum(),np.median(am[s]),(am[s]<45).mean()))
print('   median mother aspect %.2f'%np.median(asp))
vm=np.log([r['vm'] for r in ok]); per=[np.std([np.log(r['vm']) for r in ok if r['p']==p]) for p in sorted({r['p'] for r in ok})]; 
am_=[np.std([np.log(r['am']) for r in ok if r['p']==p]) for p in sorted({r['p'] for r in ok})]
print('size at division: sd ln volume within plant',np.round(per,3),'mean %.3f; sd ln area mean %.3f'%(np.mean(per),np.mean(am_)))
json.dump(dict(D=ok),open('results/meristem_div.json','w'))
