"""DataLink epoch astrometry for stars fainter than G = 16, binned like epget.py. dlget.py list.parquet outdir k n"""
import sys, os, io, time, zipfile, json, numpy as np, pandas as pd, requests
sys.path.insert(0, "."); sys.path.insert(0, "programs/clusters/src")
from gdr4.epochs import _arr, URL; import epget as G
def one(ids, out):
    f = f"{out}/{ids[0]}_{len(ids)}.parquet"
    if os.path.exists(f): return -1
    for a in range(12):
        try:
            r = requests.post(URL, data=dict(ID=",".join(map(str, ids)), RETRIEVAL_TYPE="EPOCH_ASTROMETRY", DATA_STRUCTURE="DATAMODEL_GAIA", FORMAT="csv", RELEASE="Gaia DR4", USE_ZIP_ALWAYS="true"), timeout=900)
            z = zipfile.ZipFile(io.BytesIO(r.content)); break
        except Exception as e: time.sleep(min(120, 5 * 2 ** a)); err = str(e)[:100]
    else: print("FAIL", ids[0], err, flush=True); return 0
    R = []
    for n in z.namelist():
        if not n.endswith(".csv"): continue
        d = pd.read_csv(io.BytesIO(z.read(n)), low_memory=False)
        if "source_id" not in d: continue
        for c in ("centroid_pos_al", "centroid_pos_error_al", "scan_pos_angle", "obs_time_tcb", "ccd_proc_flags", "colour_factor_al", "centroid_pos_ac"): d[c] = [(_arr(x) if isinstance(x, str) else np.array([])) for x in d[c]]
        for c in ("multipeak", "blended"): d[c] = d[c].astype(str).str.lower() == "true"
        for q in d.itertuples(index=False):
            try: x = G.binrow(q)
            except Exception: x = None
            if x is not None: R.append(x)
    d = pd.DataFrame(R, columns=G.OUT); d.to_parquet(f); return d.source_id.nunique()
if __name__ == "__main__":
    L = pd.read_parquet(sys.argv[1]).source_id.tolist(); out = sys.argv[2]; k, n = int(sys.argv[3]), int(sys.argv[4]); os.makedirs(out, exist_ok=True); N = int(os.environ.get("BATCH", 50)); B = [L[i:i + N] for i in range(0, len(L), N)]; t = time.time()
    for i in range(k, len(B), n): print(time.strftime("%T"), i, len(B), one(B[i], out), f"{time.time()-t:.0f}s", flush=True)
