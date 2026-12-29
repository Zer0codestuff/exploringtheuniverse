"""Proposal A: list of visits with the real transits and eclipses inside each, from headers and the exoplanet archive only (no spectrum is read). Output data/life/jw/visits.parquet"""
import sys,os,numpy as np,pandas as pd; sys.path.insert(0,"programs/life/src"); import remote
from concurrent.futures import ThreadPoolExecutor
d=pd.read_parquet("data/life/jw/miri_lrs.parquet"); d["pre"]=d.fileName.str.extract(r"^(jw\d{11}_\d{5})"); g=d.groupby("pre").agg(ng=("ngroups","max"),nint=("nints","max"),dur=("duration","max"),prog=("program","first")).reset_index(); g=g[(g.dur>3*3600)&(g.ng<=40)]
E=pd.read_parquet("data/life/jw/eph.parquet")
def one(r):
    try:
        K=[k for k in remote.ls("jwst/public/%s/%s/%s"%(r.pre[:7],r.pre[:13],r.pre)) if k[0].endswith("mirimage_rateints.fits")]
        if not K: return dict(pre=r.pre,note="not public")
        h,f=remote.fits(*sorted(K)[0],2); H=h[0].header; t0=h["INT_TIMES"].data["int_mid_BJD_TDB"][0]+2400000.5; t1=t0+r.dur/86400; ra,de=H["TARG_RA"],H["TARG_DEC"]; s=np.hypot((E.ra-ra)*np.cos(np.radians(de)),E.dec-de)*3600; e=E[s<60]; ev=[]
        for _,p in e.iterrows():
            ec=0 if not np.isfinite(p.pl_orbeccen) or not np.isfinite(p.pl_orblper) else p.pl_orbeccen*np.cos(np.radians(p.pl_orblper)); D=p.pl_trandur if np.isfinite(p.pl_trandur) else 2
            for kind,ph in(("transit",0),("eclipse",.5+2/np.pi*ec)):
                T0=p.pl_tranmid+ph*p.pl_orbper; n=np.ceil((t0-D/48-T0)/p.pl_orbper); T=T0+n*p.pl_orbper
                while T<t1+D/48: ev.append("%s %s %.2f %.2f"%(p.pl_name.replace(" ","_"),kind,(T-t0)*24,D)); T+=p.pl_orbper
        return dict(pre=r.pre,host=e.hostname.iloc[0] if len(e) else "",k=e.sy_kmag.iloc[0] if len(e) else np.nan,targ=H["TARGPROP"],nseg=len(K),events="; ".join(ev),note="")
    except Exception as x: return dict(pre=r.pre,note=repr(x)[:80])
with ThreadPoolExecutor(8) as ex: o=pd.DataFrame(list(ex.map(one,[r for r in g.itertuples()])))
o=g.merge(o,on="pre"); o["h"]=o.dur/3600; o.to_parquet("data/life/jw/visits.parquet"); pd.set_option("display.width",250,"display.max_colwidth",95,"display.max_rows",99); print(o.drop(columns="dur").sort_values("pre").to_string(index=False,float_format="%.2f"))
