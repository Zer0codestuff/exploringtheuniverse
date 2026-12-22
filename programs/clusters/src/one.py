"""Detailed look at single stars: one.py id [id ...]"""
import sys, glob, os, numpy as np, pandas as pd
sys.path.insert(0, "programs/clusters/src"); import vet as V, bhscan as B
def epochs(ids, dirs=("g1", "g2", "f2", "bh1", "n3201")):
    import pyarrow.dataset as ds
    R = []
    for d in dirs:
        fs = [f for f in glob.glob(f"data/clusters/ep/{d}/*.parquet") if os.path.getsize(f) > 0]
        if fs: R.append(ds.dataset(fs, format="parquet", schema=None).to_table(filter=ds.field("source_id").isin([int(i) for i in ids])).to_pandas())
    return pd.concat(R).drop_duplicates(["source_id", "tid"])
if __name__ == "__main__":
    ids = [int(x) for x in sys.argv[1:]]; s = pd.read_parquet("data/clusters/stars.parquet").set_index("source_id"); e = epochs(ids); R = []
    for i in ids:
        g = e[e.source_id == i]; o = V.vet(g, s.D[i], 1); R.append(dict(id=i, cl=s.cluster[i], G=s.phot_g_mean_mag[i], bprp=s.bp_rp[i], rrh=s.rrh[i], ruwe=s.ruwe[i], bl=g.bl.sum(), mp=g.mp.sum(), **o))
    pd.set_option("display.width", 220); print(pd.DataFrame(R).set_index("id").T.round(3).to_string())
