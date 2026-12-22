"""Stream every bulk NSS table and keep the rows inside the cluster cones -> data/clusters/nss/<table>.parquet (adds cluster, r_arcmin)."""
import re, sys, io, time, requests, numpy as np, pandas as pd, pyarrow.parquet as pq
from concurrent.futures import ThreadPoolExecutor
sys.path.insert(0, "programs/clusters/src"); import gctab as gt
H = "https://cdn.gea.esac.esa.int/Gaia/gdr4/Non-single_stars/"; O = "data/clusters/nss/"
c = gt.load(); c["ang"] = np.minimum(np.degrees(5 * c.rhl / c.D / 1e3), 0.7).clip(lower=0.03)
xyz = lambda a, d: np.c_[np.cos(np.radians(d)) * np.cos(np.radians(a)), np.cos(np.radians(d)) * np.sin(np.radians(a)), np.sin(np.radians(d))]
from scipy.spatial import cKDTree
T = cKDTree(xyz(c.ra.values, c.dec.values)); A = c.ang.values
def one(u):
    for a in range(7):
        try: b = requests.get(u, timeout=120).content; t = pq.read_table(io.BytesIO(b)); break
        except Exception: time.sleep(2 ** a)
    else: raise IOError(u)
    d = t.drop([x for x in ("solution_id",) if x in t.column_names]).to_pandas()
    bad = ~(np.isfinite(d.ra.astype(float)) & np.isfinite(d.dec.astype(float)))
    if bad.any():                                                  # purely spectroscopic rows: position from the HEALPix index in source_id
        import healpy as hp
        a, b = hp.pix2ang(4096, d.source_id.values[bad] >> 35, nest=True, lonlat=True); d.loc[bad, "ra"], d.loc[bad, "dec"] = a, b
    r, i = T.query(xyz(d.ra.values.astype(float), d.dec.values.astype(float))); r = np.degrees(2 * np.arcsin(r / 2)); k = r < A[i]
    e = d[k].copy(); e["cluster"] = c.name.values[i[k]]; e["r_arcmin"] = r[k] * 60; return e
for T0 in sys.argv[1:]:
    t0 = time.time(); L = re.findall(r"data/\S+?\.parquet", requests.get(H + T0 + "/_data_file_sizes.txt", timeout=60).text)
    with ThreadPoolExecutor(8) as ex: P = [e for e in ex.map(one, [H + T0 + "/" + x for x in L]) if len(e)]
    if P: d = pd.concat(P); d.to_parquet(O + T0 + ".parquet"); print(T0, len(d), "%.0fs" % (time.time() - t0), flush=True)
