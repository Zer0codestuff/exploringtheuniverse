"""Public survey images (CATCH service: ATLAS, Catalina since 2019-11, SkyMapper DR4) around every unmatched track within +-W days: count by source, night and depth. unk_catch.py W"""
import sys,requests,pandas as pd,numpy as np,json,os,time; D='data/solarsystem/unk/'; W=float(sys.argv[1]); c=pd.read_csv(D+'class.csv'); c=c[~c.known]; R=[]
for r in c.itertuples():
    f=D+f'decam/catch_{-r.source_id}_{W:g}.json'
    if not os.path.exists(f):
        d=lambda x:(pd.Timestamp('2010-01-01')+pd.Timedelta(days=x)).strftime('%Y-%m-%d %H:%M'); p=[('ra',f'{r.ra:.5f}'),('dec',f'{r.dec:.5f}'),('radius',20),('intersection_type','ImageIntersectsArea'),('start_date',d(r.t0-W)),('stop_date',d(r.t0+W))]
        for k in range(3):
            try: q=requests.get('https://catch-api.astro.umd.edu/fixed',params=p,timeout=120); 
            except requests.RequestException: time.sleep(5); continue
            if q.ok: open(f,'w').write(q.text); break
            time.sleep(5)
    try: j=json.load(open(f)).get('data',[])
    except Exception: continue
    if not j: continue
    x=pd.DataFrame(j); x['dt']=(pd.to_datetime(x.date)-pd.Timestamp('2010-01-01'))/pd.Timedelta(days=1)-r.t0; R.append((r.source_id,r.G)); print(r.source_id,'G %.2f dec %.0f lat %.0f'%(r.G,r.dec,r.eclat),{s:(len(v),len(set(np.floor(v.dt))),round(v.dt.abs().min(),2),v['filter'].str[:1].value_counts().to_dict(),v.maglimit.max()) for s,v in x.groupby('source')},flush=True)
