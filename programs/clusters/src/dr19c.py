"""Goal C step 3: frozen statistic with injections. dr19c.py nproc -> data/clusters/dr19/wide.parquet"""
import sys, pandas as pd; sys.path[:0] = ["programs/clusters/src", "programs/allsky"]; import ocwide as W; from concurrent.futures import ProcessPoolExecutor
if __name__ == "__main__":
    s = pd.read_parquet("data/clusters/dr19/stars.parquet").sort_values("rich", ascending=False).drop_duplicates("source_id"); G = []
    for z, ni in ((s[s.rich], 16), (s[~s.rich], 6)): G += [(n, g.assign(ID=0), 1, ni) for n, g in z.groupby("file")]
    with ProcessPoolExecutor(int(sys.argv[1])) as ex: d = pd.concat(ex.map(W.job, G, chunksize=8))
    d.to_parquet("data/clusters/dr19/wide.parquet"); print("DONE", len(d), d.source_id.nunique())
