"""Search 6, step 1: Kepler long cadence light curves (PDCSAP) of the KOI host stars, one small npz per star. Usage: tsget.py <snr_min>. Resumable."""
import sys,os,re,io,numpy as np,pandas as pd,requests
from concurrent.futures import ThreadPoolExecutor
from astropy.io import fits
O="data/life/tsym/lc/"; os.makedirs(O,exist_ok=True); B="https://stpubdata.s3.us-east-1.amazonaws.com/"; PRE="kepler/public/lightcurves/"
S=requests.Session(); S.mount("https://",requests.adapters.HTTPAdapter(max_retries=requests.packages.urllib3.util.retry.Retry(5,backoff_factor=1,status_forcelist=[429,500,502,503]),pool_maxsize=24))
EXTRA=[12557548,8639908,9941662,10748390,10619192,11554435]  # KOI-3794, KOI-2700, KOI-13, HAT-P-11, Kepler-17, Kepler-63 (controls)
def one(i):
    f=f"{O}{i}.npz"
    if os.path.exists(f): return 0
    k=f"{i:09d}"; d=B; L=sorted(set(re.findall(r"<Key>([^<]*_llc\.fits)</Key>",S.get(f"{B}?list-type=2&max-keys=1000&prefix={PRE}{k[:4]}/{k}/",timeout=120).text))); T,F,E,Q,C=[],[],[],[],[]
    for l in L:
        h=fits.open(io.BytesIO(S.get(d+l,timeout=300).content)); x=h[1].data; q=int(h[0].header.get("QUARTER",0)); g=((x["SAP_QUALITY"]&303)==0)&np.isfinite(x["PDCSAP_FLUX"])&np.isfinite(x["TIME"])   # tweak, safe mode, coarse point, Earth point, desaturation, manual exclusion. Outlier flags are ignored: they can sit in deep transits
        m=np.median(x["PDCSAP_FLUX"][g]); T.append(x["TIME"][g].astype(float)); F.append((x["PDCSAP_FLUX"][g]/m).astype(np.float32)); E.append((x["PDCSAP_FLUX_ERR"][g]/m).astype(np.float32)); Q.append(np.full(g.sum(),q,np.int8)); C.append((x["SAP_QUALITY"][g]&128)>0)
    if T: np.savez(f,t=np.concatenate(T),f=np.concatenate(F),e=np.concatenate(E),q=np.concatenate(Q),c=np.concatenate(C))
    return len(L)
if __name__=="__main__":
    k=pd.read_parquet("data/life/tsym/koi.parquet"); k=k[(k.koi_disposition!="FALSE POSITIVE")&(k.koi_model_snr>float(sys.argv[1]))]; ids=EXTRA+[int(x) for x in k.sort_values("koi_model_snr",ascending=False).kepid.drop_duplicates()]; n=0
    def safe(i):
        try: return one(i)
        except Exception as e: print("failed",i,repr(e)[:100],flush=True)
    with ThreadPoolExecutor(20) as p:
        for j,r in enumerate(p.map(safe,ids)):
            if j%50==0: print(j,len(ids),flush=True)
    print("done")
