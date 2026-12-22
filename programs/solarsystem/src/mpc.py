"""Ground-based astrometry of one numbered asteroid from the MPC API, cached."""
import json,urllib.request,os,pandas as pd,io,time
def get(num):
    f=f'data/solarsystem/mpc/{num}.parquet'
    if os.path.exists(f): return pd.read_parquet(f)
    rq=urllib.request.Request('https://data.minorplanetcenter.net/api/get-obs',data=json.dumps(dict(desigs=[str(num)],output_format=['OBS_DF'])).encode(),headers={'Content-Type':'application/json'},method='GET')
    for i in range(4):
        try: r=json.loads(urllib.request.urlopen(rq,timeout=120).read()); break
        except Exception as e: err=e; time.sleep(5*(i+1))
    else: raise err
    d=pd.DataFrame(r[0]['OBS_DF']); d=d.astype({c:str for c in d.columns if d[c].dtype==object}); d.to_parquet(f); time.sleep(.5); return d
if __name__=='__main__':
    import sys
    d=get(int(sys.argv[1])); print(d.columns.tolist()); print(d.iloc[[0,-1]].T.to_string()); print(d.stn.value_counts().head(12)); print(d.obstime.str[:4].value_counts().sort_index().to_string())
