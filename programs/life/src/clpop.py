"""Dusty star, test 5: do extreme dust discs of grown-up stars sit in denser gas than other stars? Rules in LOG.md, 2026-12-24 11:24. clpop.py list | run"""
import sys,io,re,numpy as np,pandas as pd,healpy as hp; sys.path.insert(0,"."); from gdr4 import tap as T
from astropy.coordinates import SkyCoord; import astropy.units as u
O="data/life/dusty/cloud/"
P={"HD 166191":"181030.32-233400.5","RZ Psc":"010942.07+275701.7","J0605":"060513.59-191308.4","J0609":"060917.00-150808.5","J0611":"061103.54-471129.2","J2043":"204315.23+104335.3","J0925":"092521.90-673224.8","J2301":"230112.67-585821.9","J1213":"121334.13-053543.4","J0712":"071206.54-475242.3","ID 8":"080902.49-485817.2","V488 Per":"032818.69+483947.9","HD 23514":"034638.40+225510.7","HD 15407":"023050.76+553253.3","HD 172555":"184526.93-645218.1","J1044":"104416.70-451613.9","HD 113766":"130635.80-460202.0","HD 145263":"161055.10-253121.6","EF Cha":"120705.51-784428.0","P 1121":"073542.69-145042.2","BD+20 307":"015450.34+211822.5"}
DP={"HD 166191":100.8,"EF Cha":104.5,"HD 113766":122.5,"HD 145263":141.9,"HD 172555":28.3,"RZ Psc":184.7,"ID 8":358.7,"V488 Per":173.5,"P 1121":459.2,"J0925":98.9,"J0605":262.1,"J0611":184.1,"J1213":242.1,"HD 23514":139.1,"HD 15407":49.3,"J0609":348.3,"J0712":174.3,"J2043":117.5,"J2301":158.1,"BD+20 307":117.3,"J1044":199.1}
def sync(q):
    import requests,time
    for t in range(12):
        try:
            r=requests.post("https://gea.esac.esa.int/tap-server/tap/sync",data=dict(REQUEST="doQuery",LANG="ADQL",FORMAT="csv",QUERY=q),timeout=150)
            if r.ok and r.text.startswith("source_id"): return pd.read_csv(io.StringIO(r.text))
            print("retry",r.status_code,r.text[-200:].replace("\n"," "),flush=True)
        except requests.RequestException as e: print("retry",repr(e)[:80],flush=True)
        time.sleep(8)
def pos(s): m=re.match(r"(\d\d)(\d\d)([\d.]+)([+-])(\d\d)(\d\d)([\d.]+)",s); a=[float(x) if x not in "+-" else x for x in m.groups()]; return 15*(a[0]+a[1]/60+a[2]/3600),(1 if a[3]=="+" else -1)*(a[4]+a[5]/60+a[6]/3600)
if sys.argv[1]=="list":
    R=[]; H=pd.read_parquet("data/life/heat_all.parquet",columns=["source_id","l","b","dist"])
    for n,s in P.items():
        a,d=pos(s); g=SkyCoord(a,d,unit="deg").galactic; R.append(dict(name=n,source_id=0,ra=a,dec=d,l=g.l.deg,b=g.b.deg,d=DP[n]))      # place and distance as printed in the paper
    pd.DataFrame(R).to_csv(O+"discs.csv",index=False); C=[]
    for r in R:
        if not 72<r["d"]<1200: continue
        q=H[(H.dist/r["d"]-1).abs().lt(.05)&((H.b-r["b"]).abs()<3)].copy(); q["parallax"]=1000/q.dist; q=q.sample(frac=1,random_state=3); q=q[q.source_id!=r["source_id"]].head(200); q["name"]=r["name"]; print(r["name"],len(q),flush=True); C.append(q)
    pd.concat(C).to_csv(O+"controls.csv",index=False)

R0,RAT=68.6187,1.00563685                                                                       # first inner edge [pc], ratio of the edges
_q=np.random.default_rng(5).normal(size=(200,3)); _q*=(np.random.default_rng(6).random(200)**(1/3)/np.linalg.norm(_q,axis=1))[:,None]   # 200 fixed points in the unit ball
class Map:
    def __init__(s): s.m=np.load("data/life/eden_mean.npy",mmap_mode="r"); s.v=np.vectorize
    def at(s,X):
        """density [map unit per pc] at galactic cartesian positions X [pc]; NaN outside"""
        d=np.linalg.norm(X,axis=-1); k=np.floor(np.log(d/R0)/np.log(RAT)).astype(int); l=np.degrees(np.arctan2(X[...,1],X[...,0])); b=np.degrees(np.arcsin(np.clip(X[...,2]/d,-1,1))); p=hp.ang2pix(256,l%360,b,nest=True,lonlat=True); ok=(k>=0)&(k<516); o=np.full(d.shape,np.nan); o[ok]=s.m[k[ok],p[ok]]; return o
    def ball(s,l,b,d,r):
        """mean and largest density within r pc"""
        l,b=np.radians(l),np.radians(b); c=np.asarray(d)[...,None]*np.stack([np.cos(b)*np.cos(l),np.cos(b)*np.sin(l),np.sin(b)],-1); v=s.at(c[...,None,:]+r*_q); return np.nanmean(v,-1),np.nanmax(v,-1)
if sys.argv[1]=="run":
    M=Map(); D=pd.read_csv(O+"discs.csv"); C=pd.read_csv(O+"controls.csv"); C["d"]=1000/C.parallax; o=[]
    for r in D.itertuples():
        c=C[C.name==r.name]
        if len(c)<50: continue
        x=M.ball(r.l,r.b,r.d,10.)[0]; y=M.ball(c.l.values,c.b.values,c.d.values,10.)[0]; o.append(dict(name=r.name,d=r.d,b=r.b,X=x,med=np.median(y),rank=(y<x).mean()+.5*(y==x).mean(),n=len(c)))
    o=pd.DataFrame(o); n=len(o); m=o["rank"].mean(); from scipy.stats import norm; print(o.round(6).to_string()); print("discs",n,"mean rank %.3f"%m,"expected 0.5 +- %.3f"%(1/np.sqrt(12*n)),"one-sided p %.3f"%norm.sf((m-.5)*np.sqrt(12*n))); o.to_csv(O+"pop.csv",index=False)
if sys.argv[1]=="star":
    M=Map(); l,b,d=6.190893,38.819702,102.983; H=2.8/3.1*1.87e21/3.0857e18   # A_V per pc -> H atoms per cm3 is applied below
    k=pd.read_parquet("data/life/heat_all.parquet"); k=k[k.teff.between(3900,4700)&k.dist.between(80,150)]; print("K dwarfs 80 to 150 pc",len(k))
    for r in (3.,5.,10.): x=M.ball(l,b,d,r); y=M.ball(k.l.values,k.b.values,k.dist.values,r); print("ball",r,"mean %.5f max %.5f"%tuple(x),"fraction of K dwarfs with more: mean %.3f max %.3f"%((y[0]>x[0]).mean(),(y[1]>x[1]).mean()))
