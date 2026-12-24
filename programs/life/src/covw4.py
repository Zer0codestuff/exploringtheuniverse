"""Heat check for single stars: all AllWISE columns, W4 detections at offset positions (background rate), black-body reading."""
import sys, numpy as np, pandas as pd, covext as E, covheat as H
v=pd.concat([pd.read_parquet(f"data/life/covvet_{h}.parquet") for h in("dev","held")]); c=v.copy()
cols="w1mpro,w2mpro,w3mpro,w4mpro,w1sigmpro,w2sigmpro,w3sigmpro,w4sigmpro,w3snr,w4snr,cc_flags,ext_flg,ph_qual,w3rchi2,w4rchi2,nb,w4sat,w4nm,w4m"
print(E.irsa(c[c.w4sigmpro.notna()],"allwise_p3as_psd",2010.5,cols,3).to_string())
# offsets: 24 positions per star, 60 to 240 arcsec away; W4 sources with S/N>3 inside 3 arcsec, and inside 6
rng=np.random.default_rng(5); o=[]
for r in c.itertuples():
    for k in range(24): d=rng.uniform(60,240); a=rng.uniform(0,2*np.pi); o.append(dict(source_id=int(len(o)+1),ra=r.ra+d*np.sin(a)/3600/np.cos(np.radians(r.dec)),dec=r.dec+d*np.cos(a)/3600,pmra=0.,pmdec=0.))
o=pd.DataFrame(o); t=E.irsa(o,"allwise_p3as_psd",2010.5,"w1mpro,w4mpro,w4sigmpro,w3mpro,w3sigmpro",3); print("offset positions",len(o),"with a source",len(t),"with W4 detection",t.w4sigmpro.notna().sum(),"W4<8.6:",(t.w4sigmpro.notna()&(t.w4mpro<8.6)).sum(),"W3 detection",t.w3sigmpro.notna().sum())
