"""List of all public calibrated images of DECam, 90Prime and Mosaic3 in the NOIRLab archive, 2012-09 to today -> decam/list.parquet. Two months per request, two requests at a time."""
import requests,json,time,os,pandas as pd; from concurrent.futures import ThreadPoolExecutor
D='data/solarsystem/unk/decam/'; e=pd.date_range('2012-09-01','2027-01-01',freq='45D')
def get(k):
    a,b=e[k].strftime('%Y-%m-%d'),e[k+1].strftime('%Y-%m-%d'); f=D+f'l_{a}.parquet'
    if os.path.exists(f): return
    q=dict(outfields=['md5sum','archive_filename','ra_center','dec_center','dateobs_center','ifilter','exposure','instrument'],search=[['dateobs_center',a,b],['instrument','decam','90prime','mosaic3'],['prod_type','image'],['proc_type','instcal']])
    for n in range(5):
        try:
            r=requests.post('https://astroarchive.noirlab.edu/api/adv_search/find/?limit=100000',json=q,timeout=900)
            if r.ok: x=pd.DataFrame([v for v in r.json() if 'dateobs_center' in v]); x.to_parquet(f); print(a,len(x),flush=True); return
            print(a,r.status_code,r.text[:100],flush=True)
        except Exception as x: print(a,type(x).__name__,flush=True)
        time.sleep(20)
with ThreadPoolExecutor(2) as p: list(p.map(get,range(len(e)-1)))
import glob; d=pd.concat([x for x in (pd.read_parquet(f) for f in sorted(glob.glob(D+'l_*.parquet'))) if len(x)]).drop_duplicates('md5sum'); d['t']=(pd.to_datetime(d.dateobs_center,format='ISO8601',utc=True).dt.tz_localize(None)-pd.Timestamp('2010-01-01'))/pd.Timedelta(days=1)+69.184/86400; d.sort_values('t').to_parquet(D+'list.parquet'); print('all',len(d))
