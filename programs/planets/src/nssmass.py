"""nss_masses rows of all DPAC exoplanet candidates (bulk files, no TAP) -> out/dpac_masses.parquet"""
import re, io, requests, pandas as pd, time
from concurrent.futures import ThreadPoolExecutor
H='https://cdn.gea.esac.esa.int/Gaia/gdr4/Non-single_stars/'; ids=set(pd.read_parquet('data/planets/ucd/dpac/GaiaExoplanetCandidates.parquet').source_id); R=[]
def go(u):
    for k in range(5):
        try: d=pd.read_parquet(io.BytesIO(requests.get(u,timeout=90).content)); return d[d.source_id.isin(ids)].assign(tab=u.split('/')[6])
        except Exception as e: time.sleep(2**k)
    print('FAIL',u)
for t in ('NssMasses','NssMassesSupp'):
    F=re.findall(r'(data/\S+?\.parquet)',requests.get(H+t+'/_data_file_sizes.txt',timeout=60).text); print(t,len(F),flush=True)
    with ThreadPoolExecutor(8) as ex: R+=[x for x in ex.map(go,[H+t+'/'+f for f in F]) if x is not None and len(x)]
d=pd.concat(R,ignore_index=True); d.to_parquet('programs/planets/out/dpac_masses.parquet'); print(len(d),d.source_id.nunique(),d.columns.tolist()); print('m1<0.1:',d[d.m1<=.1].source_id.nunique(),'m1<.0716:',d[d.m1<.0716].source_id.nunique()); print(d[d.m1<.0716].dropna(axis=1,how='all').to_string()[:5000])
