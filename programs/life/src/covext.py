"""Search 4: names (SIMBAD), 2MASS + AllWISE magnitudes (IRSA, positions moved to the survey epoch) for a short list of stars. Small lists only."""
import io, requests, numpy as np, pandas as pd, time
def simbad(ids):
    o=[]
    for k in range(0,len(ids),100):
        pts=",".join(f"'Gaia DR3 {s}'" for s in ids[k:k+100])
        for u in ("https://simbad.cds.unistra.fr/simbad/sim-tap/sync","https://simbad.u-strasbg.fr/simbad/sim-tap/sync","https://simbad.cfa.harvard.edu/simbad/sim-tap/sync"):
            try:
                a=requests.get(u,params=dict(request="doQuery",lang="adql",format="tsv",query=f"select i.id,b.main_id,b.otype,b.sp_type,b.nbref,a.ids from ident i join basic b on b.oid=i.oidref join ids a on a.oidref=b.oid where i.id in ({pts})"),timeout=60)
                if a.ok and "main_id" in a.text[:200]: o.append(pd.read_csv(io.StringIO(a.text),sep="\t")); break
                print(a.status_code,a.text[:200])
            except Exception as e: print(u,repr(e)[:100])
    s=pd.concat(o); s["source_id"]=s.id.str.split().str[-1].astype(np.int64); return s
def irsa(d,cat,epoch,cols,rad=2.5):
    """nearest neighbour within rad arcsec at the survey epoch"""
    dt=epoch-2017.5; dec=d.dec+d.pmdec*dt/3.6e6; ra=d.ra+d.pmra*dt/3.6e6/np.cos(np.radians(d.dec)); out=[]
    for i,(s,r,e) in enumerate(zip(d.source_id,ra,dec)):
        for k in range(4):
            try:
                a=requests.get("https://irsa.ipac.caltech.edu/TAP/sync",params=dict(QUERY=f"select ra,dec,{cols} from {cat} where contains(point('ICRS',ra,dec),circle('ICRS',{r:.6f},{e:.6f},{rad/3600:.6f}))=1",FORMAT="csv"),timeout=60)
                if a.ok: break
            except requests.RequestException: time.sleep(5)
        t=pd.read_csv(io.StringIO(a.text)); 
        if len(t):
            t["sep"]=np.hypot((t.ra-r)*np.cos(np.radians(e)),t.dec-e)*3600; t=t.sort_values("sep").iloc[:1]; t["source_id"]=s; out.append(t.drop(columns=["ra","dec"]))
    return pd.concat(out)
twomass=lambda d: irsa(d,"fp_psc",1999.5,"j_m,h_m,k_m,j_cmsig,h_cmsig,k_cmsig,ph_qual,cc_flg")
allwise=lambda d: irsa(d,"allwise_p3as_psd",2010.5,"w1mpro,w2mpro,w3mpro,w4mpro,w1sigmpro,w2sigmpro,w3sigmpro,w4sigmpro,cc_flags,ext_flg,ph_qual,w3rchi2,w4rchi2",3)
