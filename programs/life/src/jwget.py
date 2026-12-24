"""Proposal C, step 0: published JWST spectra of the cool planets (equilibrium temperature < 500 K) from the NASA Exoplanet Archive."""
import requests,re,io,os,pandas as pd,numpy as np
B="https://exoplanetarchive.ipac.caltech.edu"; O="data/life/jw/"; h=requests.get(B+"/cgi-bin/atmospheres/nph-firefly?atmospheres",timeout=100).text; w=re.search(r"/workspace/TMP_[A-Za-z0-9_]+",h).group(0)
L=pd.read_parquet(O+"list.parquet"); r=requests.get(B+"/TAP/sync",params=dict(query="select pl_name,pl_eqt,pl_rade,pl_bmasse,pl_insol,st_rad,st_teff,pl_ratror,sy_kmag from pscomppars where pl_eqt<500",format="csv"),timeout=200); p=pd.read_csv(io.StringIO(r.text)); L=L.merge(p,on="pl_name"); L=L[L.spec_type=="Transmission"]; n=0
for x in L.itertuples():
    f=O+os.path.basename(x.spec_path)
    if not os.path.exists(f):
        for base in(w+"/atmospheres/data/",w+"/atmospheres/tab1/data/",w+"/data/"):
            q=requests.get(B+base+x.spec_path,timeout=100)
            if q.status_code==200 and "DOCTYPE" not in q.text[:50]: open(f,"w").write(q.text); break
        else: print("no",x.spec_path); continue
    n+=1
L.to_parquet(O+"cool.parquet"); print(n,len(L)); print(L.groupby("pl_name")[["pl_eqt","pl_rade","pl_bmasse","st_rad","st_teff"]].first().sort_values("pl_eqt").to_string())
