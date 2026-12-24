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
    """nearest neighbour within rad arcsec at the survey epoch (IRSA Gator table upload)"""
    dt=epoch-2017.5; dec=d.dec+d.pmdec*dt/3.6e6; ra=d.ra+d.pmra*dt/3.6e6/np.cos(np.radians(d.dec))
    tb="|sid                 |ra          |dec         |\n|char                |double      |double      |\n"+"".join(f" {s:<20d} {r:12.7f} {e:12.7f} \n" for s,r,e in zip(d.source_id,ra,dec))
    for k in range(4):
        try:
            a=requests.post("https://irsa.ipac.caltech.edu/cgi-bin/Gator/nph-query",data=dict(spatial="Upload",uradius=str(rad),uradunits="arcsec",catalog=cat,outfmt="1",selcols=cols,mode="async" if False else "sync"),files=dict(filename=("t.tbl",tb)),timeout=300)
            if a.ok and "|" in a.text: break
            print(a.status_code,a.text[:300])
        except requests.RequestException as e: print(repr(e)[:100])
        time.sleep(5)
    L=[l for l in a.text.splitlines() if not l.startswith("\\")]; h=[c.strip() for c in L[0].strip("|").split("|")]; pos=[i for i,c in enumerate(L[0]) if c=="|"]
    r=[[l[p:q].strip() for p,q in zip(pos[:-1],pos[1:])] for l in L if not l.startswith("|") and l.strip()]
    t=pd.DataFrame(r,columns=h); t["source_id"]=t["sid_01" if "sid_01" in t else "sid"].astype(np.int64); t["sep"]=t.dist_x.astype(float); keep=cols.split(",")
    for c in [k for k in keep if k not in("cc_flags","ph_qual","var_flg","cc_flg")]:
        v=pd.to_numeric(t[c],errors="coerce"); t[c]=v if v.notna().any() else t[c]
    return t.sort_values("sep").drop_duplicates("source_id")[["source_id","sep"]+keep]
twomass=lambda d: irsa(d,"fp_psc",1999.5,"j_m,h_m,k_m,j_cmsig,h_cmsig,k_cmsig,ph_qual,cc_flg")
allwise=lambda d: irsa(d,"allwise_p3as_psd",2010.5,"w1mpro,w2mpro,w3mpro,w4mpro,w1sigmpro,w2sigmpro,w3sigmpro,w4sigmpro,cc_flags,ext_flg,ph_qual,w3rchi2,w4rchi2",3)
