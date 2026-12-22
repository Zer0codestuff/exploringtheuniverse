"""Same product as neigh.py from the bulk GaiaSource parquet (range reads on the CDN, archive not needed): nb/<cluster>.parquet"""
import re, os, sys, time, requests, numpy as np, pandas as pd, healpy as hp, fsspec, pyarrow.parquet as pq
from concurrent.futures import ThreadPoolExecutor
sys.path.insert(0, "programs/clusters/src"); import gctab as gt
H = "https://cdn.gea.esac.esa.int/Gaia/gdr4/GaiaSource/"; C = ["source_id", "ra", "dec", "pmra", "pmdec", "phot_g_mean_mag"]; os.makedirs("data/clusters/nb", exist_ok=True)
c = gt.load(); c["ang"] = np.minimum(np.degrees(5 * c.rhl / c.D / 1e3), 0.7).clip(lower=0.03) + .002
L = re.findall(r"data/\S+?\.parquet", requests.get(H + "_data_file_sizes.txt", timeout=60).text); F = []
for x in L:
    g = re.search(r"region=([0-9a-fA-F]+)", x)[1]; b, q = int(g[0], 16), g[1:]; lv = len(q); pix = b * 4 ** lv + (int(q, 4) if q else 0); F.append((pix << (59 - 2 * lv), ((pix + 1) << (59 - 2 * lv)) - 1, x))
F = pd.DataFrame(F, columns=["lo", "hi", "f"]); fs = fsspec.filesystem("http", block_size=2 ** 20); foot = {}
def rows(x, P):                                        # P: sorted array of level-12 pixels
    for a in range(6):
        try:
            with fs.open(H + x, cache_type="readahead") as h:
                p = pq.ParquetFile(h); j = p.schema_arrow.names.index("source_id"); O = []
                for r in range(p.metadata.num_row_groups):
                    s = p.metadata.row_group(r).column(j).statistics; lo, hi = s.min >> 35, s.max >> 35
                    if np.searchsorted(P, hi, "right") > np.searchsorted(P, lo, "left"): d = p.read_row_group(r, C).to_pandas(); O.append(d[np.isin(d.source_id.values >> 35, P) & (d.phot_g_mean_mag < 19.5)])
                return pd.concat(O) if O else None
        except Exception as e: err = str(e)[:100]; time.sleep(3 * 2 ** a)
    raise IOError(x + err)
def one(i):
    r = c.iloc[i]; f = f"data/clusters/nb/{r['name']}.parquet"; t = time.time()
    if os.path.exists(f): return
    P = np.sort(hp.query_disc(4096, hp.ang2vec(r.ra, r.dec, lonlat=True), np.radians(r.ang), inclusive=True, nest=True)); lo, hi = P[0] << 35, ((P[-1] + 1) << 35) - 1
    X = [x.f for x in F.itertuples() if np.searchsorted(P << 35, x.hi, "right") > np.searchsorted(((P + 1) << 35) - 1, x.lo, "left")]
    try:
        d = [y for y in (rows(x, P) for x in X) if y is not None]; d = pd.concat(d).drop_duplicates("source_id"); d.to_parquet(f); print(i, r["name"], len(X), len(d), f"{time.time()-t:.0f}s", flush=True)
    except Exception as e: print(i, r["name"], "ERR", len(X), str(e)[:150], flush=True)
n = pd.read_parquet("data/clusters/stars.parquet", columns=["cluster", "mem", "phot_g_mean_mag"]).query("mem and phot_g_mean_mag<16").cluster.value_counts()
o = sorted(range(len(c)), key=lambda i: -n.get(c["name"].iloc[i], 0))
if len(sys.argv) > 1: o = o[:int(sys.argv[1])]
with ThreadPoolExecutor(6) as ex: list(ex.map(one, o))
