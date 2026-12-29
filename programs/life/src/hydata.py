"""Goal 1: the MIRI spectra as used by Binet et al. (their section 2.2.1: first point of WASP-39 b, L 168-9 b, K2-18 b of Luque et al. and the last 12 of WASP-107 b W24 left out)."""
import numpy as np,pandas as pd,os,re,requests
from astropy.io import ascii
D="data/life/jw/miri/"; os.makedirs(D,exist_ok=True)
def ipac(path):
    f=D+os.path.basename(path)
    if not os.path.exists(f): q=base(); r=[x for x in (requests.get(q+m+path,timeout=100) for m in("/atmospheres/data/","/atmospheres/tab1/data/","/data/")) if x.status_code==200 and "DOCTYPE" not in x.text[:50]][0]; open(f,"wb").write(r.content)
    t=ascii.read(f,format="ipac").to_pandas(); e=(t.PL_TRANDEPERR1.abs()+t.PL_TRANDEPERR2.abs())/2; k=(e>0)&t.PL_TRANDEP.notna(); w=t.CENTRALWAVELNG[k].values.astype(float); b=t.BANDWIDTH[k].fillna(0).values.astype(float); o=np.argsort(w); w,b=w[o],b[o]
    if (b<=0).any(): b=np.gradient(w)
    return w,b,t.PL_TRANDEP[k].values[o]*1e4,e[k].values[o]*1e4       # percent -> ppm
BASE=None
def base():
    global BASE
    if BASE is None: B="https://exoplanetarchive.ipac.caltech.edu"; BASE=B+re.search(r"/workspace/TMP_[A-Za-z0-9_]+",requests.get(B+"/cgi-bin/atmospheres/nph-firefly?atmospheres",timeout=100).text).group(0)
    return BASE
def load():
    d=pd.read_parquet("data/life/jw_spectra.parquet"); d=d[d.spec_type.eq("Transmission")&d.facility.str.contains("Webb")&(d.maxwavelng>7)&(d.minwavelng>3.5)&(d.num_datapoints>=10)&(d.num_datapoints<200)]; o={}
    for x in d.itertuples():
        n={"LTT 3780 c":"TOI-732 c"}.get(x.pl_name,x.pl_name)
        if n=="K2-22 b": continue
        w,b,y,e=ipac(x.spec_path); r=re.sub(r"[^A-Za-z0-9]+"," ",str(x.note)).strip()[-22:]+" "+x.authors.split()[0]; k=(w>4.95)&(w<12.0)
        o[(n,r)]=(w[k]-b[k]/2,w[k]+b[k]/2,y[k],e[k])
    for f in("Eureka","SPARTA","exoTEDRF"):
        t=pd.read_csv(f"data/life/jw/luque/{f}_K2-18b_MIRI_LRS_R70.csv"); c=t.columns; w=t[c[0]].values; b=t[c[1]].values; e=(t[c[3]].abs()+t[c[4]].abs()).values/2 if len(c)>4 else t[c[3]].values; k=(w>5.2)&(w<12); o[("K2-18 b",f+" Luque")]=(w[k]-b[k],w[k]+b[k],t[c[2]].values[k],e[k])
    return o
if __name__=="__main__":
    for k,(a,b,y,e) in load().items(): w=1/e**2; m=(y*w).sum()/w.sum(); print(k,len(y),"%.2f-%.2f"%(a[0],b[-1]),"width %.3f"%np.median(b-a),"depth %.0f err %.0f chi2r flat %.2f"%(m,np.median(e),(((y-m)/e)**2).sum()/(len(y)-1)))
