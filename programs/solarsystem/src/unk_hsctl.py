"""Known near-Earth asteroid 2008 HS3 with the JPL orbit through the TESS measurement: where on the CCDs, offsets from the true place. unk_hsctl.py [measure]"""
import sys; sys.path[:0]=['programs/solarsystem/src','.']
import numpy as np,pandas as pd,requests,json,glob,unk_link as L,unk_tess2 as T2,unk_neopred as P; from astropy.wcs import WCS; from astropy.io import fits
D=T2.D; JD=2455197.5; tb=float(np.load(D+'fine.npz')['tb']); nm=sys.argv[2] if len(sys.argv)>2 else '2008 HS3'
r=requests.get('https://ssd.jpl.nasa.gov/api/horizons.api',params=dict(format='text',COMMAND=f"'DES={nm};'",OBJ_DATA='NO',MAKE_EPHEM='YES',EPHEM_TYPE='VECTORS',CENTER="'500@0'",REF_PLANE='FRAME',REF_SYSTEM='ICRF',OUT_UNITS='AU-D',VEC_TABLE='2',CSV_FORMAT='YES',TIME_TYPE='TDB',TLIST=f"'{JD+tb:.7f}'"),timeout=60).text; y=np.array([float(v) for v in r[r.find('$$SOE')+5:r.find('$$EOE')].strip().split(',')[2:8]]); json.dump(dict(y=y.tolist(),t0=tb,C=(np.eye(6)*1e-8).tolist()),open(D+'hs3.json','w'))
tp=T2.tess(); t=tb+np.arange(-8,14,1.); a,d=T2.path(y,tb,tp,t); X=L.Q.prop(tb,y[None],np.zeros((1,3)),t)[:,0,:3]; g=[P.geo(X[i][None],t[i]) for i in range(len(t))]; H=21.7; V=[H+5*np.log10(float(k[1][0]*k[2][0]))+float(P.ph(k[3])[0]) for k in g]
for i in range(len(t)): print('%+.0f RA %.2f Dec %.2f dist %.3f V %.1f phase %.0f'%(t[i]-tb,a[i],d[i],g[i][1][0],V[i],np.degrees(g[i][3][0])),end='')if 0 else None
W={c:WCS(fits.Header.fromstring(str(np.load(sorted(glob.glob(D+f'tess/tess*-2-{c}-*.npz'))[5])['hdr']))) for c in (1,2,3)}
for i in range(len(t)):
    w=[]; 
    for c in W:
        x,yy=W[c].all_world2pix(a[i],d[i],0,quiet=True); x-=44
        if 0<x<2048 and 0<yy<2048: w.append((c,int(x),int(yy)))
    print('%+.0f RA %.2f Dec %.2f dist %.3f V %.1f phase %.0f'%(t[i]-tb,a[i],d[i],g[i][1][0],V[i],np.degrees(g[i][3][0])),w)
if len(sys.argv)>1 and sys.argv[1]=='measure':
    import unk_tess3 as T3
    R=pd.concat([T3.measure(y,tb,p,q,.5,2.) for p,q in ((-3.2,5.2),(8.3,12.5))]); print(R[['day','n','ccd','sn','sn0','dx','dy','L','T']].round(2).to_string())
