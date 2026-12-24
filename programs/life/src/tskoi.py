"""Search 6, step 0: planet tables (NASA Exoplanet Archive, read only)."""
import requests,io,pandas as pd
B="https://exoplanetarchive.ipac.caltech.edu/TAP/sync"
def q(s): r=requests.get(B,params=dict(query=s,format="csv"),timeout=300); r.raise_for_status(); return pd.read_csv(io.StringIO(r.text))
k=q("select kepid,kepoi_name,kepler_name,koi_disposition,koi_pdisposition,koi_period,koi_time0bk,koi_duration,koi_depth,koi_ror,koi_impact,koi_model_snr,koi_num_transits,koi_kepmag,koi_steff,koi_slogg,koi_prad,koi_fpflag_ss,koi_fpflag_co,koi_count from cumulative"); k.to_parquet("data/life/tsym/koi.parquet")
print(len(k),k.koi_disposition.value_counts().to_dict())
g=k[k.koi_disposition!="FALSE POSITIVE"]
for s in (30,50,100,200,500,1000): print(s,(g.koi_model_snr>s).sum(),g[g.koi_model_snr>s].kepid.nunique())
t=q("select tid,toi,tfopwg_disp,pl_tranmid,pl_orbper,pl_trandurh,pl_trandep,st_tmag,st_teff,pl_rade from toi"); t.to_parquet("data/life/tsym/toi.parquet"); print(len(t),t.tfopwg_disp.value_counts().to_dict())
