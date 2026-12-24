"""Search 4 tests T1 to T4 for all stars with rs > 0.40 in data/life/cov_<half>.parquet. Usage: covvet.py dev|held -> data/life/covvet_<half>.parquet"""
import sys, os, numpy as np, pandas as pd, covspec as V, covext as E, covast as T, covcn as N
D="data/life/"; h=sys.argv[1]; s=pd.read_parquet(D+f"cov_{h}.parquet"); dev=pd.read_parquet(D+"cov_dev.parquet")
c=s[s.rs>.40].copy().reset_index(drop=True); print(h,len(c))
# ordinary stars for the infrared model (development half)
p=D+"cov_irref.parquet"
if not os.path.exists(p):
    o=dev[(abs(dev.rs)<.12)&(dev.dist<250)]; o=pd.concat([g.sample(min(len(g),120),random_state=1) for _,g in o.groupby(pd.cut(o.bp_rp,np.arange(.85,1.95,.1)))]); o=o.merge(E.twomass(o),on="source_id",how="left").merge(E.allwise(o),on="source_id",how="left",suffixes=("","_w")); o.to_parquet(p)
o=pd.read_parquet(p)
f=lambda d: np.c_[np.ones(len(d)),d.bp_rp-1.2,(d.bp_rp-1.2)**2,(d.bp_rp-1.2)**3,d.mh,d.mh**2,d.mh*(d.bp_rp-1.2)]
c=c.merge(E.twomass(c),on="source_id",how="left").merge(E.allwise(c),on="source_id",how="left",suffixes=("","_w"))
for b,m in(("J","j_m"),("H","h_m"),("K","k_m"),("W1","w1mpro"),("W2","w2mpro")):
    y=(o[m]+5*np.log10(o.parallax/100)-o.rs).values; k=np.isfinite(y)
    for _ in range(5): a=np.linalg.lstsq(f(o)[k],y[k],rcond=None)[0]; r=y-f(o)@a; sg=1.48*np.nanmedian(abs(r[k])); k=np.isfinite(y)&(abs(r)<3.5*sg)
    c["d"+b]=c[m]+5*np.log10(c.parallax/100)-f(c)@a; print(b,"scatter of ordinary stars",round(sg,3))
# heat: W1-W3 and W1-W4 against ordinary stars
for m,e in(("w3mpro","w3sigmpro"),("w4mpro","w4sigmpro")):
    y=o.w1mpro-o[m]; k=o[e].notna()&(o[e]<.15); md=np.median(y[k]) if k.sum()>10 else 0.05; sd=1.48*np.median(abs(y[k]-md)) if k.sum()>10 else .05
    c["x"+m[:2]]=c.w1mpro-c[m]-md; c["z"+m[:2]]=np.where(c[e].notna(),c["x"+m[:2]]/np.hypot(c[e].fillna(.3),sd),np.nan); print(m,"ordinary stars colour",round(float(md),3),round(float(sd),3),int(k.sum()))
# chemistry
A,ref=N.index(dev); v,cap=N.vector(); a=A@v/cap**2; od=abs(dev.rs)<.15; edges=[25,30,40,55,80,130]; sg=lambda x:1.48*np.median(abs(x-np.median(x))); md=np.median(a[od]); b=np.digitize(dev.sn,edges); S=np.array([sg(a[od&(b==i)]) for i in range(7)])
Ac,_=N.index(c,ref); c["cnz"]=(Ac@v/cap**2-md)/S[np.digitize(c.sn,edges)]
# any anomaly: Mahalanobis distance of the coefficient anomalies, as a percentile of ordinary stars of similar S/N
C=np.cov(A[od&(dev.sn>40)].T); iC=np.linalg.inv(C+np.eye(52)*1e-6); m2=lambda q: np.einsum("ij,jk,ik->i",q,iC,q); dm,cm=m2(A),m2(Ac)
c["anom"]=[(dm[od&(abs(np.log(dev.sn/x))<.25)]<y).mean() for x,y in zip(c.sn,cm)]
c["cnpct"]=[((a[od&(abs(np.log(dev.sn/x))<.25)&(abs(dev.mh-q)<.12)]-md)/S[np.digitize(x,edges)]<y).mean() for x,y,q in zip(c.sn,c.cnz,c.mh)]
# parallax
t=[]
for i in c.source_id:
    try: t.append(T.test(int(i)))
    except Exception as ex: t.append(dict(source_id=i)); print(i,repr(ex)[:80])
c=c.merge(pd.DataFrame(t)[["source_id","plx","e_plx","dchi_year","plx_free","e_plx_free","plx_h1","e_h1","plx_h2","e_h2"]],on="source_id",how="left")
c["zhalf"]=(c.plx_h1-c.plx_h2)/np.hypot(c.e_h1,c.e_h2); c["zfree"]=(c.plx_free-c.parallax*10**(-.2*c.rs))/c.e_plx_free   # sigma by which the free fit rejects the parallax of a normal star
c["vt"]=4.74*np.hypot(c.pmra,c.pmdec)/c.parallax; c.to_parquet(D+f"covvet_{h}.parquet"); pd.set_option("display.width",300)
print(c.sort_values("rs",ascending=False)[["source_id","rs","dJ","dH","dK","dW1","xw3","zw3","xw4","zw4","cnz","cnpct","anom","zhalf","zfree","dchi_year","vt","dist","phot_g_mean_mag","bp_rp","mh","sn"]].to_string(float_format="%.3g"))
