"""Proposal B, step 1: list of public HARPS and UVES spectra in the ESO archive, best spectra per star (read only)."""
import requests,io,pandas as pd,sys
def tap(q):
    for t in range(4):
        r=requests.post("https://archive.eso.org/tap_obs/sync",data=dict(REQUEST="doQuery",LANG="ADQL",FORMAT="csv",QUERY=q,MAXREC=2000000),timeout=580)
        if r.ok and "dp_id" in r.text[:300]: return pd.read_csv(io.StringIO(r.text))
        print(r.status_code,r.text[:300])
o=[]
for a in range(0,360,30):
    d=tap(f"select dp_id,target_name,s_ra,s_dec,snr,t_exptime,t_min,access_estsize,instrument_name,obs_release_date from ivoa.ObsCore where instrument_name='HARPS' and dataproduct_type='spectrum' and snr>60 and s_ra>={a} and s_ra<{a+30}"); print(a,len(d),flush=True); o.append(d)
d=pd.concat(o); d.to_parquet("data/life/pm/harps.parquet"); print(len(d),d.snr.describe())
