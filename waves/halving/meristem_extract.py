"""Willis et al. 2016 shoot meristem L1: per-cell volumes (3D), tilt-corrected L1 areas, and 2D shapes, per time point -> results/willis_cells.npz (pickle-free json per plant).
Run: ~/av2atg/scalerich/bio/.venv/bin/python -I meristem_extract.py plant1 ..."""
import sys,glob,gzip,re,ast,json,numpy as np,tifffile
from scipy import ndimage as ndi
ROOT='/Users/avazquez/av2atg/scalerich/bio/data/raw/plant_willis2016/PNAS'
OUT='/Users/avazquez/av2atg/scalerich/waves/halving/results'
for plant in sys.argv[1:]:
    files=glob.glob(f'{ROOT}/{plant}/segmentation_tiffs/*hrs_*.tif.gz')
    tm={int(re.match(r'(\d+)hrs',f.split('/')[-1]).group(1)):f for f in files}
    res=ast.literal_eval(''.join(l for l in open(f'{ROOT}/{plant}/{plant}_tiff_resolutions.txt') if not l.startswith('#')).strip())
    rd={int(r[0][:-3]):r for r in res}; out={}
    for t in sorted(tm):
        a=tifffile.imread(gzip.open(tm[t])); xr=rd[t][1][0]; zr=rd[t][1][2]/rd[t][2]
        vol=np.bincount(a.ravel())*(xr*xr*zr)
        fg=a!=1; has=fg.any(0); top=a.shape[0]-1-fg[::-1].argmax(0); lab=np.take_along_axis(a,top[None],0)[0].astype(np.int64); lab[~has]=0; lab[lab==1]=0
        h=ndi.gaussian_filter(np.where(has,top,0).astype(float),5)*zr; gy,gx=np.gradient(h,xr); met=np.sqrt(1+gx*gx+gy*gy)
        n=lab.max()+1; L=lab.ravel(); yy,xx=np.indices(lab.shape); m=met.ravel()*xr*xr
        # intrinsic 2D second moments from tangent-plane coordinates would need local frames; projected moments used, with slope stored
        A=np.bincount(L,m,n); P=np.bincount(L,minlength=n).astype(float); X=np.bincount(L,xx.ravel()*xr,n); Y=np.bincount(L,yy.ravel()*xr,n); Z=np.bincount(L,h.ravel(),n)
        XX=np.bincount(L,(xx.ravel()*xr)**2,n);YY=np.bincount(L,(yy.ravel()*xr)**2,n);XY=np.bincount(L,xx.ravel()*yy.ravel()*xr*xr,n); SL=np.bincount(L,np.hypot(gx,gy).ravel(),n)
        GX=np.bincount(L,gx.ravel(),n);GY=np.bincount(L,gy.ravel(),n)
        out[t]={int(i):[float(vol[i]),float(A[i]),float(P[i]),float(X[i]),float(Y[i]),float(Z[i]),float(XX[i]),float(YY[i]),float(XY[i]),float(SL[i]/P[i]),float(GX[i]/P[i]),float(GY[i]/P[i])] for i in np.nonzero(P>0)[0] if i>1}
        print(plant,t,a.shape,len(out[t]),'xr %.3f zr %.3f'%(xr,zr),flush=True)
    json.dump(out,open(f'{OUT}/willis_{plant}.json','w'))
