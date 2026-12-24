"""Search 5 (waste heat with an energy balance): AllWISE profile fluxes from IRSA for all stars of search 4 (data/life/cov_all.parquet), positions moved to 2010.5.
Also a null: the same query at positions 45 arcsec to the north and to the east of the stars (radius 6 arcsec), which measures the rate of unrelated mid-infrared sources. Resumable: data/life/heat/{star,north,east}_<k>.parquet"""
import os, sys, time, numpy as np, pandas as pd, covext as E, rvsio as R
C="ra,dec,w1mpro,w2mpro,w3mpro,w4mpro,w1sigmpro,w2sigmpro,w3sigmpro,w4sigmpro,w1flux,w1sigflux,w2flux,w2sigflux,w3flux,w3sigflux,w4flux,w4sigflux,w1rchi2,w2rchi2,w3rchi2,w4rchi2,nb,na,cc_flags,ext_flg,ph_qual,var_flg,w3sat,w4sat,j_m_2mass,h_m_2mass,k_m_2mass"
d=pd.read_parquet(R.D+"cov_all.parquet",columns=["source_id","ra","dec","pmra","pmdec"]).sort_values("source_id").reset_index(drop=True); N=5000; O=R.D+"heat/"
def go(name,off,rad,step):
    for k in range(0,len(d),N*step):
        p=f"{O}{name}_{k//N:03d}.parquet"
        if os.path.exists(p): continue
        q=d.iloc[k:k+N].copy()
        if name=="north": q["dec"]+=off/3600
        if name=="east": q["ra"]+=off/3600/np.cos(np.radians(q.dec))
        t=time.time()
        for a in range(5):
            try: r=E.irsa(q,"allwise_p3as_psd",2010.5,C,rad); assert len(r)>.2*len(q) or name!="star"; break
            except Exception as x: print(name,k,repr(x)[:200],flush=True); time.sleep(30)
        else: continue
        for c in ("cc_flags","ext_flg","ph_qual","var_flg"): r[c]=r[c].astype(str)
        r.to_parquet(p); print(time.strftime("%H:%M"),name,k,len(q),len(r),f"{time.time()-t:.0f}s",flush=True)
go("star",0,3,1); go("north",45,6,4); go("east",45,6,4); print("DONE")
