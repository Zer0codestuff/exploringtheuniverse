"""Archive images that should contain the near-Earth body: DECam (NOIRLab archive list) and SkyMapper DR4. unk_neoarch.py ORBIT.json decam|sm"""
import sys; sys.path[:0]=['programs/solarsystem/src','.']
import numpy as np,pandas as pd,io,os,json,requests,time,unk_neopred as P,unk_neoztf as N,unk_link as L; from concurrent.futures import ThreadPoolExecutor
D=N.D; JD=N.JD; TT=N.TT; s=P.load(sys.argv[1]); tb=s['t0']; A=D+'arch/'; os.makedirs(A,exist_ok=True)
if sys.argv[2]=='decam':
    rows=[]
    for a,b in (('2019-02-01','2019-03-14'),('2019-03-14','2019-04-24'),('2019-04-24','2019-06-01'),('2019-06-01','2019-07-10'),('2019-07-10','2019-09-05')):
        p=A+f'decam_{a}.json'
        if not os.path.exists(p):
            q=dict(outfields=['md5sum','archive_filename','ra_center','dec_center','dateobs_center','ifilter','exposure','proc_type','prod_type','instrument'],search=[['dateobs_center',a,b],['instrument','decam','90prime','mosaic3'],['prod_type','image'],['proc_type','instcal']]); r=requests.post('https://astroarchive.noirlab.edu/api/adv_search/find/?limit=60000',json=q,timeout=600); open(p,'w').write(r.text)
        rows+=[x for x in json.load(open(p)) if 'dateobs_center' in x]
    d=pd.DataFrame(rows); d['t']=(pd.to_datetime(d.dateobs_center,format='ISO8601',utc=True).dt.tz_localize(None)-pd.Timestamp('2010-01-01'))/pd.Timedelta(days=1)+TT; d=d[d.ra_center.notna()].sort_values('t').reset_index(drop=True); print(len(d),'exposures'); T=np.arange(d.t.min()-.1,d.t.max()+.2,.02); a,de,C,V=N.place(s,T,st='W84'); u=np.c_[np.cos(np.radians(de))*np.cos(np.radians(a)),np.cos(np.radians(de))*np.sin(np.radians(a)),np.sin(np.radians(de))]; w=np.stack([np.interp(d.t,T,u[:,k]) for k in range(3)],1); w/=np.linalg.norm(w,axis=1)[:,None]; c=L.uv(d.ra_center.values,d.dec_center.values); d['sep']=np.degrees(np.arccos(np.clip((w*c).sum(1),-1,1))); d['V']=np.interp(d.t,T,V); d['ra']=np.degrees(np.arctan2(w[:,1],w[:,0]))%360; d['dec']=np.degrees(np.arcsin(w[:,2])); h=d[d.sep<1.3]; h.to_csv(A+'decam_hits.csv',index=False); print(h[['t','dateobs_center','ifilter','exposure','sep','V','ra','dec','instrument','archive_filename']].to_string()); print('nearest',d.sort_values('sep')[['dateobs_center','sep','V','ifilter','exposure']].head(8).to_string())
else:
    T=[]; 
    for day in np.arange(np.floor(tb)-55,np.floor(tb)+30): T+=list(day+np.arange(.36,.86,.035))
    T=np.array(T)+0; a,de,C,V=N.place(s,T,st='Q55'); k=np.flatnonzero((de<5)&(V<21.6)); print(len(k),'queries',flush=True)
    def q(i):
        f=A+f'sm_{T[i]:.3f}.csv'
        if not os.path.exists(f):
            for n in range(4):
                try: r=requests.get('https://api.skymapper.nci.org.au/public/siap/dr4/query',params=dict(POS=f'{a[i]:.5f},{de[i]:.5f}',SIZE='0.02',BAND='all',FORMAT='image/fits',INTERSECT='OVERLAPS',MJD_START=f'{T[i]-TT+55197-.02:.5f}',MJD_END=f'{T[i]-TT+55197+.02:.5f}',RESPONSEFORMAT='CSV'),timeout=60); 
                except requests.RequestException: time.sleep(3); continue
                if r.status_code==200: open(f,'w').write(r.text); break
                time.sleep(3)
        try: return pd.read_csv(f)
        except Exception: return None
    with ThreadPoolExecutor(3) as e: R=[x for x in e.map(q,k) if x is not None and len(x)]
    if not R: print('no image'); sys.exit()
    d=pd.concat(R).drop_duplicates('unique_image_id'); t=d.mjd_obs.values-55197+TT+d.exptime.values/2/86400; o=np.argsort(t); d,t=d.iloc[o],t[o]; p=N.place(s,t,st='Q55'); d=d.assign(t=t,ra=p[0],dec=p[1],V=p[3],sig=[np.linalg.eigvalsh(c)[1]**.5 for c in p[2]]); d.to_csv(A+'sm_hits.csv',index=False); print(d[['t','band','exptime','mjd_obs','ra','dec','V','sig','unique_image_id','image_type']].round(4).to_string())
