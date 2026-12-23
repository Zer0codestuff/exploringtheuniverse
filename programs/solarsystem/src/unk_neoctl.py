"""Control of the ZTF search: known near-Earth asteroids moving fast, state from JPL, same code for place, trail filter and S/N. unk_neoctl.py NAME DAY0 DAY1 (days since J2010) H"""
import sys; sys.path[:0]=['programs/solarsystem/src','.']
import numpy as np,pandas as pd,requests,io,unk_link as L,unk_neoztf as N,unk_neoztf2 as N2,unk_ztf as Z
name,a,b,H=sys.argv[1],float(sys.argv[2]),float(sys.argv[3]),float(sys.argv[4]); JD=N.JD
r=requests.get('https://ssd.jpl.nasa.gov/api/horizons.api',params=dict(format='text',COMMAND=f"'DES={name};'",OBJ_DATA='NO',MAKE_EPHEM='YES',EPHEM_TYPE='VECTORS',CENTER="'500@0'",REF_PLANE='FRAME',REF_SYSTEM='ICRF',OUT_UNITS='AU-D',VEC_TABLE='2',CSV_FORMAT='YES',TIME_TYPE='TDB',TLIST=f"'{JD+a:.6f}'"),timeout=60).text; y=np.array([float(v) for v in r[r.find('$$SOE')+5:r.find('$$EOE')].strip().split(',')[2:8]]); s=dict(y=y,t0=a,C=np.eye(6)*1e-12); n=0
for day in np.arange(np.floor(a)+.35,b):
    for h in (-.1,0.,.1):
        p=N.place(s,np.array([day+h]),H); 
        if p[1][0]<-25 or p[3][0]>19.8: continue
        q=Z.get('https://irsa.ipac.caltech.edu/ibe/search/ztf/products/sci',params=dict(POS=f'{p[0][0]:.5f},{p[1][0]:.5f}',WHERE=f'obsjd>{JD+day+h-.05-N.TT} AND obsjd<{JD+day+h+.05-N.TT}',SIZE='.05',ct='csv'))
        try: m=pd.read_csv(io.StringIO(q.text))
        except Exception: continue
        for _,x in m.iterrows():
            tm=x.obsjd+x.exptime/2/86400-JD+N.TT; q2=N.place(s,np.array([tm]),H); x=pd.Series(dict(jd=x.obsjd,exp=x.exptime,filt=x.filtercode,fd=int(x.filefracday),field=int(x.field),ccd=int(x.ccdid),qid=int(x.qid)))
            try: k=N2.maps(s,x,half=60)
            except Exception as e: print('no',e); continue
            if k is None or min(k['S'].shape)<40: continue
            ix,iy=int(round(k['X']-k['xa'])),int(round(k['Y']-k['ya'])); c=k['S'][max(iy-5,0):iy+6,max(ix-5,0):ix+6]
            if c.shape!=(11,11): continue
            j=np.unravel_index(np.nan_to_num(c,nan=-9).argmax(),c.shape); print('%.3f %s V %.1f trail %.1f px S/N %.1f mag %.2f offset px %d %d'%(tm,x.filt,q2[3][0],k['L'],np.nanmax(c),k['zp']-2.5*np.log10(max(k['F'][iy-5+j[0],ix-5+j[1]],1e-3)),j[1]-5,j[0]-5),flush=True); n+=1
            if n>=8: sys.exit()
