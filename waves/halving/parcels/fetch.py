"""Download parcel geometry only (no owner or address fields), rings in local projection metres -> data/<name>.npz (one row per parcel)."""
import json,sys,urllib.request,urllib.parse,numpy as np,time,os
def get(u,p):
    for k in range(5):
        try: 
            with urllib.request.urlopen(u+'/query',data=urllib.parse.urlencode(p).encode(),timeout=90) as r: d=json.load(r)
            if 'error' in d: raise RuntimeError(str(d['error'])[:200])
            return d
        except Exception as e: err=e; time.sleep(3*(k+1))
    raise err
def hull(P):
    P=P[np.lexsort((P[:,1],P[:,0]))]
    def half(Q):
        h=[]
        for q in Q:
            while len(h)>1 and (h[-1][0]-h[-2][0])*(q[1]-h[-2][1])-(h[-1][1]-h[-2][1])*(q[0]-h[-2][0])<=0: h.pop()
            h.append(q)
        return h
    a=half(P);b=half(P[::-1]); return np.array(a[:-1]+b[:-1])
def row(rings):
    R=[np.array(r)[:,:2] for r in rings]
    ar=lambda r:.5*np.sum(r[:-1,0]*r[1:,1]-r[1:,0]*r[:-1,1]); A=abs(sum(ar(r) for r in R))
    if A<=0: return None
    P=np.vstack(R); c=P.mean(0); H=hull(P-c)
    if len(H)<3: return None
    e=np.roll(H,-1,0)-H; th=np.arctan2(e[:,1],e[:,0]); best=None
    for t in th:
        x=H@np.array([np.cos(t),np.sin(t)]);y=H@np.array([-np.sin(t),np.cos(t)]);a=np.ptp(x)*np.ptp(y)
        if best is None or a<best[0]: best=(a,np.ptp(x),np.ptp(y),t)
    a,w,h,t=best
    if w<h: w,h,t=h,w,t+np.pi/2
    return [A,w,h,A/a,t%np.pi,c[0],c[1],len(R)]
def county(u,where,sr,name,step,extra=None):
    if os.path.exists(f'data/{name}.npz'): return
    ids=get(u,dict(where=where,returnIdsOnly='true',f='json')); ids=sorted(ids['objectIds']); out=[]
    for i in range(0,len(ids),step):
        d=get(u,dict(objectIds=','.join(map(str,ids[i:i+step])),outFields='OBJECTID',returnGeometry='true',outSR=sr,f='json'))
        for f in d['features']:
            g=f.get('geometry')
            if g and g.get('rings'):
                r=row(g['rings'])
                if r: out.append(r)
    out=np.array(out); np.savez_compressed(f'data/{name}.npz',d=out); print(name,len(ids),'parcels',len(out),flush=True)
if __name__=='__main__':
    os.makedirs('data',exist_ok=True)
    WI='https://services3.arcgis.com/n6uYoouQZW75n5WI/arcgis/rest/services/Wisconsin_Statewide_Parcels_DB/FeatureServer/0'
    if sys.argv[1]=='list':
        d=get(WI,dict(where='1=1',outFields='CONAME',returnDistinctValues='true',returnGeometry='false',f='json')); c=sorted({f['attributes']['CONAME'] for f in d['features'] if f['attributes']['CONAME']})
        drop={'MILWAUKEE','DANE','WAUKESHA','BROWN','RACINE','OUTAGAMIE','WINNEBAGO','KENOSHA'}; r=[x for x in c if x.upper() not in drop]
        p=[str(v) for v in np.random.default_rng(20261125).permutation(r)[:6]]; print(len(c),len(r),p); json.dump(p,open('counties.json','w'))
    elif sys.argv[1]=='wi':
        for c in json.load(open('counties.json'))[int(sys.argv[2]):int(sys.argv[3])]: county(WI,f"CONAME='{c}'",3071,'WI_'+c.replace(' ','_'),250)
    elif sys.argv[1]=='vt':
        VT='https://services1.arcgis.com/BkFxaEFNwHqX3tAw/arcgis/rest/services/FS_VCGI_OPENDATA_Cadastral_VTPARCELS_poly_standardized_parcels_SP_v1/FeatureServer/0'
        d=get(VT,dict(where='1=1',outFields='TOWN',returnDistinctValues='true',returnGeometry='false',f='json')); tw=sorted({f['attributes']['TOWN'] for f in d['features'] if f['attributes']['TOWN']})
        p=[str(v) for v in np.random.default_rng(20261125).permutation(tw)[:40]]; json.dump(p,open('vt_towns.json','w'))
        county(VT,"PROPTYPE='PARCEL' AND TOWN IN ("+','.join("'"+x.replace("'","''")+"'" for x in p)+")",32145,'VT_40towns',250)
