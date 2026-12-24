"""CCD layout of DECam calibrated files: corners of every CCD in the tangent plane about the field centre (CRVAL), with CCDNUM and extension number -> decam/layout.csv. unk_declay.py FILE"""
import sys; from astropy.io import fits; from astropy.wcs import WCS; import numpy as np,pandas as pd,warnings; warnings.filterwarnings('ignore'); R=[]
with fits.open(sys.argv[1]) as h:
    for i in range(1,len(h)):
        d=h[i].header; w=WCS(d); a0,d0=np.radians(d['CRVAL1']),np.radians(d['CRVAL2']); nx,ny=d.get('ZNAXIS1',d.get('NAXIS1')),d.get('ZNAXIS2',d.get('NAXIS2')); a,b=np.radians(w.all_pix2world([0,nx-1,nx-1,0],[0,0,ny-1,ny-1],0)); c=np.sin(d0)*np.sin(b)+np.cos(d0)*np.cos(b)*np.cos(a-a0); X=np.degrees(np.cos(b)*np.sin(a-a0)/c); Y=np.degrees((np.cos(d0)*np.sin(b)-np.sin(d0)*np.cos(b)*np.cos(a-a0))/c); R.append(dict(ext=i,name=d['EXTNAME'],ccd=d['CCDNUM'],x0=X.min(),x1=X.max(),y0=Y.min(),y1=Y.max()))
r=pd.DataFrame(R); r.to_csv('data/solarsystem/unk/decam/layout.csv',index=False); print(len(r)); print(r.iloc[::12].round(3).to_string())
